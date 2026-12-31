bl_info = {
    "name": "Toolpath Generator",
    "author": "Jan Kokeš <kokeskokeskokes@gmail.com>",
    "version": (1, 0, 9),
    "blender": (4, 2, 0),
    "location": "View3D > Sidebar > Toolpath Generator",
    "description": "Slices meshes into analytical cubic Bezier toolpaths with sharp-edge preservation and corner feedrate planning",
    "category": "Object",
}

import bpy
import math
import bmesh
from mathutils import Vector
from mathutils.geometry import intersect_line_plane
from bpy.props import FloatProperty, IntProperty, BoolProperty, PointerProperty, EnumProperty, StringProperty, CollectionProperty
from bpy.types import PropertyGroup, Operator, Panel, UIList
from bpy_extras.io_utils import ExportHelper


# ==============================================================================
# 1. TVOJE GEOMETRICKÁ A BÉZIEROVA MATEMATIKA (OČIŠTĚNÁ A SJEDNOCENÁ)
# ==============================================================================

def velikostvektoru(P, Q):
    return math.sqrt(
        (P[0] - Q[0]) ** 2 +
        (P[1] - Q[1]) ** 2 +
        (P[2] - Q[2]) ** 2
    )


def majistejnysmer(A, B, C, D, tolerance):
    velAB = velikostvektoru(A, B)
    velCD = velikostvektoru(C, D)
    jmenovatel = velAB + velCD
    if jmenovatel == 0:
        return 1
    u = [A[0] - B[0], A[1] - B[1]]
    v = [C[0] - D[0], C[1] - D[1]]
    citatel = u[0] * v[1] - u[1] * v[0]
    return 1 if abs(citatel / jmenovatel) < tolerance else 0


def pravybody(u, b):
    R, Q = u[0], u[1]
    T, U = R, Q
    if velikostvektoru([R[0], R[1], 0.0], [b[0], b[1], 0.0]) > velikostvektoru([Q[0], Q[1], 0.0], [b[0], b[1], 0.0]):
        T, U = Q, R
    vec = [T[0] - U[0], T[1] - U[1]]
    P1 = [U[0] + vec[1], U[1] - vec[0]]
    P2 = [U[0] - vec[1], U[1] + vec[0]]
    return [P1, P2]


def prusecikskolmiciprochazejicibodem(A, u):
    dx = u[1][0] - u[0][0]
    dy = u[1][1] - u[0][1]
    denom = dx * dx + dy * dy
    if denom == 0:
        return [A[0], A[1]]
    t = ((A[0] - u[0][0]) * dx + (A[1] - u[0][1]) * dy) / denom
    return [u[0][0] + t * dx, u[0][1] + t * dy]


def zrcadlibodvbode(B, S):
    return [2.0 * S[0] - B[0], 2.0 * S[1] - B[1]]


def point_in_poly_2d(pt, poly):
    x, y = pt[0], pt[1]
    inside = False
    n = len(poly)
    if n < 3:
        return False
    p1x, p1y = poly[0][0], poly[0][1]
    for i in range(1, n + 1):
        p2x, p2y = poly[i % n][0], poly[i % n][1]
        if y > min(p1y, p2y):
            if y <= max(p1y, p2y):
                if x <= max(p1x, p2x):
                    if p1y != p2y:
                        xinters = (y - p1y) * (p2x - p1x) / (p2y - p1y) + p1x
                    if p1x == p2x or x <= xinters:
                        inside = not inside
        p1x, p1y = p2x, p2y
    return inside


def signed_area_2d(poly):
    area = 0.0
    n = len(poly)
    for i in range(n):
        j = (i + 1) % n
        area += poly[i][0] * poly[j][1]
        area -= poly[j][0] * poly[i][1]
    return area * 0.5


def dylkaKrivky(body, H1, H2, tolerance):
    A, E = body[0], body[-1]
    if len(body) == 2:
        Ba = [(H1[0] - A[0]) * 0.25 + A[0], (H1[1] - A[1]) * 0.25 + A[1], (H1[2] - A[2]) * 0.25 + A[2]]
        Bb = [(E[0] - H2[0]) * 0.25 + H2[0], (E[1] - H2[1]) * 0.25 + H2[1], (E[2] - H2[2]) * 0.25 + H2[2]]
        B = [(Bb[0] - Ba[0]) * 0.25 + Ba[0], (Bb[1] - Ba[1]) * 0.25 + Ba[1], (Bb[2] - Ba[2]) * 0.25 + Ba[2]]
        Ca = [(H1[0] - A[0]) * 0.5 + A[0], (H1[1] - A[1]) * 0.5 + A[1], (H1[2] - A[2]) * 0.5 + A[2]]
        Cb = [(E[0] - H2[0]) * 0.5 + H2[0], (E[1] - H2[1]) * 0.5 + H2[1], (E[2] - H2[2]) * 0.5 + H2[2]]
        C = [(Cb[0] - Ca[0]) * 0.5 + Ca[0], (Cb[1] - Ca[1]) * 0.5 + Ca[1], (Cb[2] - Ca[2]) * 0.5 + Ca[2]]
        Da = [(H1[0] - A[0]) * 0.75 + A[0], (H1[1] - A[1]) * 0.75 + A[1], (H1[2] - A[2]) * 0.75 + A[2]]
        Db = [(E[0] - H2[0]) * 0.75 + H2[0], (E[1] - H2[1]) * 0.75 + H2[1], (E[2] - H2[2]) * 0.75 + H2[2]]
        D = [(Db[0] - Da[0]) * 0.75 + Da[0], (Db[1] - Da[1]) * 0.75 + Da[1], (Db[2] - Da[2]) * 0.75 + Da[2]]
        sub = [A, B, C, D, E]
        d_old = velikostvektoru(A, E)
        d_new = (velikostvektoru(A, B) + velikostvektoru(B, C) +
                 velikostvektoru(C, D) + velikostvektoru(D, E))
        if d_new - tolerance < d_old:
            return d_new
        return dylkaKrivky(sub, H1, H2, tolerance)
    else:
        usecek = len(body) - 1
        body2 = []
        for i in range(usecek, 0, -1):
            t = (2 * i - 1) / (2.0 * usecek)
            bodA = [(H1[0] - A[0]) * t + A[0], (H1[1] - A[1]) * t + A[1], (H1[2] - A[2]) * t + A[2]]
            bodB = [(E[0] - H2[0]) * t + H2[0], (E[1] - H2[1]) * t + H2[1], (E[2] - H2[2]) * t + H2[2]]
            bod = [(bodB[0] - bodA[0]) * t + bodA[0], (bodB[1] - bodA[1]) * t + bodA[1], (bodB[2] - bodA[2]) * t + bodA[2]]
            body2.insert(0, bod)
        noveBody = []
        for i in range(usecek):
            noveBody.append(body[i])
            noveBody.append(body2[i])
        noveBody.append(body[usecek])
        d_new = sum(velikostvektoru(noveBody[k], noveBody[k + 1]) for k in range(len(noveBody) - 1))
        d_old = sum(velikostvektoru(body[k], body[k + 1]) for k in range(len(body) - 1))
        if d_new - tolerance < d_old or len(noveBody) > 512:
            return d_new
        return dylkaKrivky(noveBody, H1, H2, tolerance)


# ==============================================================================
# 2. VÝPOČET BÉZIEROVÝCH MADEL & KINEMATIKY (FEED_FROM / FEED_TO)
# ==============================================================================

def compute_bezier_handles_for_loop(pts, sharp_indices, vyska, handle_ratio, tolerance):
    """
    Z uzavřené smyčky bodů `pts` a množiny ostrých indexů `sharp_indices`
    spočítá Bézierova madla M1 (výstupní z bodu i) a M2 (vstupní do bodu i+1).
    """
    n = len(pts)
    if n < 2:
        return []

    # 1. Výpočet normálových bodů pro každý vrchol smyčky
    normalovybody = []
    for ind in range(n):
        u1 = (ind - 1) % n
        u2 = (ind + 1) % n
        D = prusecikskolmiciprochazejicibodem(pts[ind], [pts[u1], pts[u2]])
        if point_in_poly_2d(D, pts):
            D = zrcadlibodvbode(D, pts[ind])
        D.append(vyska)
        normalovybody.append(D)

    segments = []
    for ii in range(n):
        ii_next = (ii + 1) % n
        A = pts[ii]
        C = pts[ii_next]
        B = normalovybody[ii]
        D = normalovybody[ii_next]

        # Pokud je vrchol ostrý (Sharp edge), madlo se srovná podél přímky k sousedovi
        if ii in sharp_indices:
            pravy1 = pravybody([A, C], A)
            pravy1[0].append(vyska)
            pravy1[1].append(vyska)
            B = pravy1[1] if velikostvektoru(pravy1[0], D) > velikostvektoru(pravy1[1], D) else pravy1[0]

        if ii_next in sharp_indices:
            pravy2 = pravybody([A, C], C)
            pravy2[0].append(vyska)
            pravy2[1].append(vyska)
            D = pravy2[1] if velikostvektoru(pravy2[0], B) > velikostvektoru(pravy2[1], B) else pravy2[0]

        vzdalenostmezibody = velikostvektoru(A, C)
        if vzdalenostmezibody < tolerance:
            segments.append((A, C, A, C))
            continue

        soused1 = (ii - 1) % n
        soused2 = (ii + 2) % n
        vels1 = max(tolerance, velikostvektoru(pts[soused1], A))
        vels2 = max(tolerance, velikostvektoru(pts[soused2], C))

        pom1 = vels1 / (vels1 + vels2)
        pom2 = vels2 / (vels1 + vels2)
        len1 = vzdalenostmezibody * handle_ratio * (2.0 * pom1)
        len2 = vzdalenostmezibody * handle_ratio * (2.0 * pom2)

        # Omezení délky madla na max 45 % délky úsečky, aby nedocházelo k přetočení smyčky
        max_h = vzdalenostmezibody * 0.45
        len1 = min(len1, max_h)
        len2 = min(len2, max_h)

        if majistejnysmer(A, B, C, D, tolerance):
            M = [(A[0] + C[0]) * 0.5, (A[1] + C[1]) * 0.5, vyska]
            velam = max(tolerance, velikostvektoru(A, M))
            M1 = [A[0] + (M[0] - A[0]) * (len1 / velam), A[1] + (M[1] - A[1]) * (len1 / velam), vyska]
            velbm = max(tolerance, velikostvektoru(C, M))
            M2 = [C[0] + (M[0] - C[0]) * (len2 / velbm), C[1] + (M[1] - C[1]) * (len2 / velbm), vyska]
        else:
            pravej1 = pravybody([A, B], B)
            pravej2 = pravybody([C, D], D)
            pravej1[0].append(vyska)
            pravej1[1].append(vyska)
            pravej2[0].append(vyska)
            pravej2[1].append(vyska)

            M = pravej1[0] if velikostvektoru(pravej1[0], D) < velikostvektoru(pravej1[1], D) else pravej1[1]
            velAM = max(tolerance, velikostvektoru(A, M))
            M1 = [A[0] + (M[0] - A[0]) * (len1 / velAM), A[1] + (M[1] - A[1]) * (len1 / velAM), vyska]

            N = pravej2[0] if velikostvektoru(pravej2[0], B) < velikostvektoru(pravej2[1], B) else pravej2[1]
            velCN = max(tolerance, velikostvektoru(C, N))
            M2 = [C[0] + (N[0] - C[0]) * (len2 / velCN), C[1] + (N[1] - C[1]) * (len2 / velCN), vyska]

        segments.append((A, C, M1, M2))

    return segments


def bezier_min_radius(P0, M1, M2, P1, samples=8):
    """Odhadne minimální poloměr křivosti R (v metrech) na kubickém Bézierově segmentu."""
    p0, p1, p2, p3 = Vector(P0), Vector(M1), Vector(M2), Vector(P1)
    min_r = 1e6
    for i in range(samples + 1):
        t = i / float(samples)
        u = 1.0 - t
        # První derivace B'(t)
        d1 = (3.0 * u * u * (p1 - p0) +
              6.0 * u * t * (p2 - p1) +
              3.0 * t * t * (p3 - p2))
        # Druhá derivace B''(t)
        d2 = (6.0 * u * (p2 - 2.0 * p1 + p0) +
              6.0 * t * (p3 - 2.0 * p2 + p1))
        speed = d1.length
        if speed < 1e-8:
            continue
        cross_mag = d1.cross(d2).length
        if cross_mag > 1e-9:
            r = (speed ** 3) / cross_mag
            if r < min_r:
                min_r = r
    return min_r

def compute_segment_feedrates(segments, seg_types, feed_max, feed_corner_min, accel_max, units_in_mm=True):
    """
    Spočítá feed_from a feed_to (mm/min) podle typu zóny:
    - 'RAPID' (přejezd nad obrobkem): 100 % feed_max (červená)
    - 'WALL'  (těsně u stěny obrobku): pomalejší řez (max 45 % feed_max, v rozích až feed_corner_min)
    - 'ROUGH' (spirála dál od stěny): střední rychlost (max 75 % feed_max), v obloucích omezená podle R
    """
    n = len(segments)
    if n == 0:
        return [], []

    unit_to_mm = 1.0 if units_in_mm else 1000.0

    # Cílová cestovní rychlost samotného segmentu podle zóny
    seg_cruise = []
    for i in range(n):
        stype = seg_types[i] if i < len(seg_types) else 'ROUGH'
        if stype == 'RAPID':
            base_v = feed_max
        elif stype == 'WALL':
            # U stěny obrobku pomalejší řez (~35 % maxima)
            base_v = feed_corner_min + (feed_max - feed_corner_min) * 0.35
        else:  # 'ROUGH' - mimo hlavní plochy středně rychlý (~75 % maxima)
            base_v = feed_corner_min + (feed_max - feed_corner_min) * 0.75

        # Omezení podle poloměru křivosti R samotného oblouku (čím menší R, tím pomalejší)
        r_min_mm = bezier_min_radius(*segments[i]) * unit_to_mm
        if r_min_mm < 500.0 and stype != 'RAPID':
            # Dostředivé zrychlení v oblouku (násobíme 2.5x pro plynulé škálování s poloměrem R)
            v_arc_mm_min = math.sqrt(max(0.0, (accel_max * 2.5) * r_min_mm)) * 60.0
            base_v = min(base_v, max(feed_corner_min, v_arc_mm_min))

        seg_cruise.append(base_v)

    # Maximální povolená rychlost v každém uzlu (přechod mezi segmenty)
    node_v = [feed_max] * (n + 1)
    node_v[0] = feed_corner_min
    node_v[n] = feed_corner_min

    for i in range(1, n):
        prev_seg = segments[i - 1]
        curr_seg = segments[i]
        t_prev = seg_types[i - 1] if (i - 1) < len(seg_types) else 'ROUGH'
        t_curr = seg_types[i] if i < len(seg_types) else 'ROUGH'

        # Přechod z přejezdu do řezu -> zpomalit na nájezdovou rychlost
        if t_prev != t_curr:
            node_v[i] = feed_corner_min
            continue

        v_in = Vector(prev_seg[1]) - Vector(prev_seg[3])
        if v_in.length < 1e-8:
            v_in = Vector(prev_seg[1]) - Vector(prev_seg[0])

        v_out = Vector(curr_seg[2]) - Vector(curr_seg[0])
        if v_out.length < 1e-8:
            v_out = Vector(curr_seg[1]) - Vector(curr_seg[0])

        if v_in.length > 1e-8 and v_out.length > 1e-8:
            angle = v_in.normalized().angle(v_out.normalized())
        else:
            angle = math.pi

        max_allowed = min(seg_cruise[i - 1], seg_cruise[i])
        if angle >= (math.pi * 0.45):  # Ostrý roh >= ~80 deg -> dobrzdit na feed_corner_min
            node_v[i] = feed_corner_min
        elif angle > 0.20:  # Mírný zlom (12..80 deg) -> plynulé zpomalení
            factor = max(0.0, 1.0 - (angle / (math.pi * 0.45)))
            node_v[i] = feed_corner_min + (max_allowed - feed_corner_min) * (factor ** 1.5)
        else:  # Plynulý přechod (rovinka -> oblouk R nebo oblouk R -> rovinka)
            node_v[i] = max_allowed

    # Fyzikální look-ahead akcelerace a brzdění: v_end^2 = v_start^2 + 2 * a * s
    # Dopředný průchod (zrychlování ze zatáčky)
    for i in range(n):
        dist_mm = velikostvektoru(segments[i][0], segments[i][1]) * unit_to_mm
        eff_accel = (accel_max * 8.0) if seg_types[i] == 'RAPID' else (accel_max * 2.5)
        v0_s = node_v[i] / 60.0
        v_reach_s = math.sqrt(v0_s * v0_s + 2.0 * eff_accel * dist_mm)
        node_v[i + 1] = min(node_v[i + 1], v_reach_s * 60.0, seg_cruise[i])

    # Zpětný průchod (dobrzďování před dalším ostrým rohem)
    for i in range(n - 1, -1, -1):
        dist_mm = velikostvektoru(segments[i][0], segments[i][1]) * unit_to_mm
        eff_accel = (accel_max * 8.0) if seg_types[i] == 'RAPID' else (accel_max * 2.5)
        v1_s = node_v[i + 1] / 60.0
        v_brake_s = math.sqrt(v1_s * v1_s + 2.0 * eff_accel * dist_mm)
        node_v[i] = min(node_v[i], v_brake_s * 60.0, seg_cruise[i])

    feed_from = [node_v[i] for i in range(n)]
    feed_to = [node_v[i + 1] for i in range(n)]

    return feed_from, feed_to


def offset_bezier_segments(segments, sharp_indices, offset_dist, round_corners=True):
    """
    Pravý Rolling-Ball ofset:
    - round_corners=True (vnější obvod): vnější rohy se zaoblí čtvrtkruhem 'r' pro rychlý průjezd.
    - round_corners=False (vnitřní kapsy): rohy zůstávají ostré (bez obloučků), aby nepřestřelily stěnu kapsy.
    """
    n = len(segments)
    if n == 0 or abs(offset_dist) < 1e-8:
        return list(segments), set(sharp_indices)

    z_val = segments[0][0][2]

    edge_dirs = []
    edge_norms = []
    for i in range(n):
        A = Vector((segments[i][0][0], segments[i][0][1]))
        C = Vector((segments[i][1][0], segments[i][1][1]))
        d = C - A
        if d.length > 1e-7:
            d.normalize()
        else:
            d = Vector((1.0, 0.0))
        edge_dirs.append(d)
        edge_norms.append(Vector((d.y, -d.x)))

    built = []
    for i in range(n):
        prev_i = (i - 1) % n
        A = Vector((segments[i][0][0], segments[i][0][1]))
        C = Vector((segments[i][1][0], segments[i][1][1]))

        n_prev = edge_norms[prev_i]
        n_curr = edge_norms[i]
        d_prev = edge_dirs[prev_i]
        d_curr = edge_dirs[i]

        p_start = A + n_curr * offset_dist
        p_prev_end = A + n_prev * offset_dist

        # Zjistíme, zda je roh vypouklý ve směru ofsetu (skalární součin normály předchozí hrany a směru nové hrany)
        # Pokud nová hrana uhýbá od směru ofsetu (dot < 0), jde o vnější roh, který nástroj objíždí obloučkem 'r'
        bend_out = (n_prev * offset_dist).dot(d_curr)
        is_convex_for_offset = round_corners and (bend_out < -1e-4)

        if is_convex_for_offset and (p_start - p_prev_end).length > 1e-5:
            arc_chord = (p_start - p_prev_end).length
            h_arc = arc_chord * 0.39
            m1_arc = p_prev_end + d_prev * h_arc
            m2_arc = p_start - d_curr * h_arc
            built.append((p_prev_end, p_start, m1_arc, m2_arc))

        p_end = C + n_curr * offset_dist
        d_next = edge_dirs[(i + 1) % n]
        n_next = edge_norms[(i + 1) % n]
        bend_next = (n_curr * offset_dist).dot(d_next)
        is_next_convex = round_corners and (bend_next < -1e-4)

        if not is_next_convex:
            p_next_start = C + n_next * offset_dist
            cross = d_curr.x * d_next.y - d_curr.y * d_next.x
            if abs(cross) > 1e-4:
                diff = p_next_start - p_end
                t = (diff.x * d_next.y - diff.y * d_next.x) / cross
                if abs(t) <= abs(offset_dist) * 2.0:
                    p_end = p_end + d_curr * t

        if not is_convex_for_offset:
            cross_p = d_prev.x * d_curr.y - d_prev.y * d_curr.x
            if abs(cross_p) > 1e-4:
                diff_p = p_start - p_prev_end
                t_p = (diff_p.x * d_curr.y - diff_p.y * d_curr.x) / cross_p
                if abs(t_p) <= abs(offset_dist) * 2.0:
                    p_start = p_prev_end + d_prev * t_p

        seg_v = p_end - p_start
        # Segment přidáme jen tehdy, když se při průsečíku v rohu nepřetočil dozadu (dot(d_curr) > 1e-5)
        if seg_v.dot(d_curr) > 1e-5:
            m1_edge = p_start + seg_v * 0.333
            m2_edge = p_end - seg_v * 0.333
            built.append((p_start, p_end, m1_edge, m2_edge))

    if len(built) < 3:
        return [], set()

    offset_segs = []
    m = len(built)
    for k in range(m):
        curr_b = built[k]
        next_b = built[(k + 1) % m]
        offset_segs.append((
            [curr_b[0].x, curr_b[0].y, z_val],
            [next_b[0].x, next_b[0].y, z_val],
            [curr_b[2].x, curr_b[2].y, z_val],
            [curr_b[3].x, curr_b[3].y, z_val],
        ))

    return offset_segs, set()


# ==============================================================================
# 3. PROŘEZÁNÍ MESHE PO VRSTVÁCH Z A DETEKCE SHARP HRAN
# ==============================================================================

def slice_mesh_at_z(bm, z_height, sharp_edge_indices, tol=1e-6):
    """
    Prořízne BMesh vodorovnou rovinou z = z_height.
    Vrací seznam uzavřených smyček: [(pts_list, sharp_vertex_set, is_hole), ...]
    """
    plane_co = Vector((0.0, 0.0, z_height))
    plane_no = Vector((0.0, 0.0, 1.0))

    raw_segments = []
    for face in bm.faces:
        hits = []
        for edge in face.edges:
            v1 = edge.verts[0].co
            v2 = edge.verts[1].co
            z1, z2 = v1.z - z_height, v2.z - z_height

            if abs(z1) <= tol and abs(z2) <= tol:
                is_sh = edge.index in sharp_edge_indices
                hits.append((v1.copy(), is_sh))
                hits.append((v2.copy(), is_sh))
            elif (z1 > tol and z2 < -tol) or (z1 < -tol and z2 > tol):
                pt = intersect_line_plane(v1, v2, plane_co, plane_no)
                if pt is not None:
                    is_sh = edge.index in sharp_edge_indices
                    hits.append((pt, is_sh))
            elif abs(z1) <= tol:
                is_sh = edge.index in sharp_edge_indices
                hits.append((v1.copy(), is_sh))
            elif abs(z2) <= tol:
                is_sh = edge.index in sharp_edge_indices
                hits.append((v2.copy(), is_sh))

        unique_hits = []
        for pt, is_sh in hits:
            found = False
            for idx_u, (upt, ush) in enumerate(unique_hits):
                if (pt - upt).length <= tol * 5.0:
                    unique_hits[idx_u] = (upt, ush or is_sh)
                    found = True
                    break
            if not found:
                unique_hits.append((pt, is_sh))

        if len(unique_hits) == 2:
            p_a, sh_a = unique_hits[0]
            p_b, sh_b = unique_hits[1]
            if (p_a - p_b).length > tol * 2.0:
                is_dup = False
                for (ea, _), (eb, _) in raw_segments:
                    if ((p_a - ea).length <= tol * 5.0 and (p_b - eb).length <= tol * 5.0) or \
                       ((p_a - eb).length <= tol * 5.0 and (p_b - ea).length <= tol * 5.0):
                        is_dup = True
                        break
                if not is_dup:
                    raw_segments.append(((p_a, sh_a), (p_b, sh_b)))

    if not raw_segments:
        return []

    loops = []
    unused = list(raw_segments)
    snap_tol = tol * 10.0

    while unused:
        (p0, sh0), (p1, sh1) = unused.pop(0)
        chain_pts = [[p0.x, p0.y, z_height], [p1.x, p1.y, z_height]]
        chain_sharp = set()
        if sh0:
            chain_sharp.add(0)
        if sh1:
            chain_sharp.add(1)

        grew = True
        while grew:
            grew = False
            head = Vector(chain_pts[0])
            tail = Vector(chain_pts[-1])
            if (head - tail).length <= snap_tol and len(chain_pts) > 3:
                chain_pts.pop()
                if len(chain_pts) in chain_sharp:
                    chain_sharp.remove(len(chain_pts))
                chain_sharp.add(0)
                break

            for idx, ((a, sha), (b, shb)) in enumerate(unused):
                if (a - tail).length <= snap_tol:
                    if sha:
                        chain_sharp.add(len(chain_pts) - 1)
                    chain_pts.append([b.x, b.y, z_height])
                    if shb:
                        chain_sharp.add(len(chain_pts) - 1)
                    unused.pop(idx)
                    grew = True
                    break
                elif (b - tail).length <= snap_tol:
                    if shb:
                        chain_sharp.add(len(chain_pts) - 1)
                    chain_pts.append([a.x, a.y, z_height])
                    if sha:
                        chain_sharp.add(len(chain_pts) - 1)
                    unused.pop(idx)
                    grew = True
                    break
                elif (b - head).length <= snap_tol:
                    if shb:
                        chain_sharp.add(0)
                    chain_pts.insert(0, [a.x, a.y, z_height])
                    chain_sharp = {s + 1 for s in chain_sharp}
                    if sha:
                        chain_sharp.add(0)
                    unused.pop(idx)
                    grew = True
                    break
                elif (a - head).length <= snap_tol:
                    if sha:
                        chain_sharp.add(0)
                    chain_pts.insert(0, [b.x, b.y, z_height])
                    chain_sharp = {s + 1 for s in chain_sharp}
                    if shb:
                        chain_sharp.add(0)
                    unused.pop(idx)
                    grew = True
                    break

        if len(chain_pts) >= 3:
            if (Vector(chain_pts[0]) - Vector(chain_pts[-1])).length <= snap_tol:
                if (len(chain_pts) - 1) in chain_sharp:
                    chain_sharp.add(0)
                chain_pts.pop()
            chain_sharp = {s for s in chain_sharp if s < len(chain_pts)}

            # Sloučení bodů, které leží na jedné přímce (eliminace zbytečných uzlů z triangulace)
            cleaned_pts = []
            cleaned_sharp = set()
            m_pts = len(chain_pts)
            for idx_p in range(m_pts):
                p_prev = Vector((chain_pts[(idx_p - 1) % m_pts][0], chain_pts[(idx_p - 1) % m_pts][1]))
                p_curr = Vector((chain_pts[idx_p][0], chain_pts[idx_p][1]))
                p_next = Vector((chain_pts[(idx_p + 1) % m_pts][0], chain_pts[(idx_p + 1) % m_pts][1]))
                v1 = p_curr - p_prev
                v2 = p_next - p_curr
                is_collinear = False
                if v1.length > 1e-8 and v2.length > 1e-8:
                    if abs(v1.normalized().cross(v2.normalized())) < 1e-3:
                        is_collinear = True
                if not is_collinear or len(chain_pts) <= 4:
                    if idx_p in chain_sharp:
                        cleaned_sharp.add(len(cleaned_pts))
                    cleaned_pts.append(chain_pts[idx_p])

            if len(cleaned_pts) >= 3:
                loops.append((cleaned_pts, cleaned_sharp))

    valid_loops = []
    for pts, sh_set in loops:
        if abs(signed_area_2d(pts)) > tol * 10.0:
            valid_loops.append((pts, sh_set))

    # Odstranění duplicitních / koplanárních okruhů se stejnou plochou (typicky přechod dna kapsy)
    dedup_loops = []
    for pts, sh_set in valid_loops:
        a_cur = abs(signed_area_2d(pts))
        cx_c = sum(p[0] for p in pts) / len(pts)
        cy_c = sum(p[1] for p in pts) / len(pts)
        is_same = False
        for o_pts, _ in dedup_loops:
            a_oth = abs(signed_area_2d(o_pts))
            cx_o = sum(p[0] for p in o_pts) / len(o_pts)
            cy_o = sum(p[1] for p in o_pts) / len(o_pts)
            if abs(a_cur - a_oth) < tol * 50.0 and math.hypot(cx_c - cx_o, cy_c - cy_o) < tol * 20.0:
                is_same = True
                break
        if not is_same:
            dedup_loops.append((pts, sh_set))

    results = []
    for i, (pts, sh_set) in enumerate(dedup_loops):
        depth = 0
        test_pt = pts[0]
        for j, (other_pts, _) in enumerate(dedup_loops):
            if i != j and point_in_poly_2d(test_pt, other_pts):
                depth += 1
        is_hole = (depth % 2 == 1)

        # Pokud je v kapsovém dně vystouplý prstenec (depth == 2) a uvnitř něj je další díra (depth == 3),
        # zkontrolujeme, zda má prstenec dostatečnou tloušťku stěny pro objíždění zvenku – jinak jde o hranu stupňovité kapsy
        if not is_hole and depth >= 2:
            has_inner_hole = any(
                k != i and point_in_poly_2d(dedup_loops[k][0][0], pts)
                for k in range(len(dedup_loops))
            )
            if has_inner_hole:
                # Jde o vnější hranu prstence uvnitř kapsy -> frézujeme ji jako součást kapsy (is_hole = True), ne jako vnější ostrov
                is_hole = True

        area = signed_area_2d(pts)
        need_reverse = (not is_hole and area < 0) or (is_hole and area > 0)
        if need_reverse:
            n = len(pts)
            pts = list(reversed(pts))
            sh_set = {(n - 1 - s) for s in sh_set}

        results.append((pts, sh_set, is_hole))

    return results


def offset_polygon_2d(pts, dist, z_height, tol=1e-5):
    """
    Posune uzavřenou 2D smyčku `pts` o `dist`:
    - kladné `dist` = ven (expand)
    - záporné `dist` = dovnitř (shrink)
    Vrací seznam nových smyček [(new_pts, new_sharp_set), ...]
    """
    n = len(pts)
    if n < 3 or abs(dist) < tol:
        return [(pts, set())]

    new_pts = []
    for i in range(n):
        p_prev = Vector((pts[(i - 1) % n][0], pts[(i - 1) % n][1]))
        p_curr = Vector((pts[i][0], pts[i][1]))
        p_next = Vector((pts[(i + 1) % n][0], pts[(i + 1) % n][1]))

        v1 = (p_curr - p_prev)
        v2 = (p_next - p_curr)
        if v1.length < tol or v2.length < tol:
            continue
        v1.normalize()
        v2.normalize()

        # Pravotočivá vnější normála pro CCW polygon (pro díru CW míří dovnitř díry = ven z materiálu)
        n1 = Vector((v1.y, -v1.x))
        n2 = Vector((v2.y, -v2.x))

        bisector = n1 + n2
        if bisector.length < tol:
            offset_vec = n1 * dist
        else:
            bisector.normalize()
            cos_half = max(0.25, bisector.dot(n1))  # Ochrana proti extrémním špičkám
            offset_vec = bisector * (dist / cos_half)

        res_p = p_curr + offset_vec
        new_pts.append([res_p.x, res_p.y, z_height])

    if len(new_pts) < 3:
        return []

    # Kontrola, zda se polygon při smršťování nepřevrátil naruby (změna znaménka plochy)
    old_area = signed_area_2d(pts)
    new_area = signed_area_2d(new_pts)
    if (old_area > 0 and new_area <= tol) or (old_area < 0 and new_area >= -tol):
        return []

    return [(new_pts, set())]


def generate_layer_offset_loops(loops, z_height, is_additive, settings, tol):
    """
    Z obrysových smyček jedné vrstvy vygeneruje všechny ofsetované smyčky
    pro tisk (dovnitř) nebo frézování (ven okolo ostrovů).
    """
    scale = 1.0 if settings.units_in_mm else 0.001
    all_generated = []

    if is_additive:
        nozzle = settings.nozzle_diameter * scale
        step = nozzle * (settings.infill_stepover / 100.0)
        first_offset = -nozzle * 0.5  # První dráha o půl trysky dovnitř od obrysu

        for pts, sharp_set, is_hole in loops:
            # Přidáme obrysovou smyčku
            cur_loops = offset_polygon_2d(pts, first_offset, z_height, tol)
            if cur_loops:
                all_generated.append((cur_loops[0][0], sharp_set, is_hole))
                cur_pts = cur_loops[0][0]
                # Generujeme další vnitřní smyčky, dokud se vejdou
                for _ in range(200):
                    nxt = offset_polygon_2d(cur_pts, -step, z_height, tol)
                    if not nxt:
                        break
                    cur_pts = nxt[0][0]
                    all_generated.append((cur_pts, set(), is_hole))
    else:
        tool_d = settings.tool_diameter * scale
        step = tool_d * (settings.mill_stepover / 100.0)
        max_dist = settings.stock_offset * scale
        first_offset = tool_d * 0.5  # Nástroj jede o poloměr nástroje vně od stěny

        for pts, sharp_set, is_hole in loops:
            cur_loops = offset_polygon_2d(pts, first_offset, z_height, tol)
            if cur_loops:
                all_generated.append((cur_loops[0][0], sharp_set, is_hole))
                cur_pts = cur_loops[0][0]
                traveled = 0.0
                while traveled + step <= max_dist + tol:
                    nxt = offset_polygon_2d(cur_pts, step, z_height, tol)
                    if not nxt:
                        break
                    cur_pts = nxt[0][0]
                    traveled += step
                    all_generated.append((cur_pts, set(), is_hole))

    return all_generated


def slice_mesh_raster_line(bm, axis, coord_val, sharp_edge_indices, tool_r, handle_ratio, sharp_angle_rad, tol=1e-6):
    """
    Prořízne BMesh svislou rovinou (axis='X' -> řeže podél X při Y=coord_val; axis='Y' -> řeže podél Y při X=coord_val).
    Vytvoří horní spojitý profil (u, z), odsadí ho o poloměr nástroje tool_r a spočítá Bézierova madla
    se zachováním ostrých hran. Vrací seznam 3D segmentů [(P0, P1, M1, M2), ...].
    """
    if axis == 'X':
        plane_co = Vector((0.0, coord_val, 0.0))
        plane_no = Vector((0.0, 1.0, 0.0))
    else:
        plane_co = Vector((coord_val, 0.0, 0.0))
        plane_no = Vector((1.0, 0.0, 0.0))

    raw_segs = []
    for face in bm.faces:
        hits = []
        for edge in face.edges:
            v1 = edge.verts[0].co
            v2 = edge.verts[1].co
            d1 = (v1.y - coord_val) if axis == 'X' else (v1.x - coord_val)
            d2 = (v2.y - coord_val) if axis == 'X' else (v2.x - coord_val)
            is_sh = edge.index in sharp_edge_indices

            if abs(d1) <= tol and abs(d2) <= tol:
                hits.append((v1.copy(), is_sh))
                hits.append((v2.copy(), is_sh))
            elif (d1 > tol and d2 < -tol) or (d1 < -tol and d2 > tol):
                pt = intersect_line_plane(v1, v2, plane_co, plane_no)
                if pt is not None:
                    hits.append((pt, is_sh))
            elif abs(d1) <= tol:
                hits.append((v1.copy(), is_sh))
            elif abs(d2) <= tol:
                hits.append((v2.copy(), is_sh))

        uniq = []
        for pt, sh in hits:
            found = False
            for idx_u, (upt, ush) in enumerate(uniq):
                if (pt - upt).length <= tol * 5.0:
                    uniq[idx_u] = (upt, ush or sh)
                    found = True
                    break
            if not found:
                uniq.append((pt, sh))

        if len(uniq) == 2:
            pa, sha = uniq[0]
            pb, shb = uniq[1]
            ua = pa.x if axis == 'X' else pa.y
            ub = pb.x if axis == 'X' else pb.y
            if abs(ua - ub) > tol * 2.0 or abs(pa.z - pb.z) > tol * 2.0:
                if ua > ub:
                    pa, pb = pb, pa
                    sha, shb = shb, sha
                raw_segs.append(((pa, sha), (pb, shb)))

    if not raw_segs:
        return []

    # Vytvoříme vzorkovací body podél osy U a vezmeme vždy nejvyšší Z (horní obrys, aby fréza nepodjela pod model)
    u_coords = set()
    for (pa, _), (pb, _) in raw_segs:
        ua = pa.x if axis == 'X' else pa.y
        ub = pb.x if axis == 'X' else pb.y
        u_coords.add(round(ua, 5))
        u_coords.add(round(ub, 5))

    sorted_u = sorted(u_coords)
    if len(sorted_u) < 2:
        return []

    # Pro každý uzel U najdeme nejvyšší Z zleva i zprava (zachová svislé stěny kapes bez šikmých přechodů!)
    profile_pts = []
    for idx_u, u_val in enumerate(sorted_u):
        z_left = -1e18
        z_right = -1e18
        sh_left = False
        sh_right = False

        for (pa, sha), (pb, shb) in raw_segs:
            ua = pa.x if axis == 'X' else pa.y
            ub = pb.x if axis == 'X' else pb.y
            # Přeskočíme čistě svislé segmenty (ua == ub), jejich horní i dolní bod nesou šikmé/vodorovné hrany
            if abs(ub - ua) <= tol * 2.0:
                continue

            if abs(ub - u_val) <= tol * 5.0:  # Segment přichází zleva do u_val
                if pb.z > z_left + tol * 2.0:
                    z_left = pb.z
                    sh_left = shb
                elif abs(pb.z - z_left) <= tol * 2.0:
                    sh_left = sh_left or shb

            if abs(ua - u_val) <= tol * 5.0:  # Segment odchází z u_val doprava
                if pa.z > z_right + tol * 2.0:
                    z_right = pa.z
                    sh_right = sha
                elif abs(pa.z - z_right) <= tol * 2.0:
                    sh_right = sh_right or sha

            if ua + tol < u_val < ub - tol:  # Průběžný segment nad/pod u_val
                t = (u_val - ua) / (ub - ua)
                z_interp = pa.z + t * (pb.z - pa.z)
                if z_interp > z_left + tol * 2.0:
                    z_left = z_interp
                    sh_left = False
                if z_interp > z_right + tol * 2.0:
                    z_right = z_interp
                    sh_right = False

        if z_left > -1e17 and z_right > -1e17:
            if abs(z_left - z_right) <= tol * 5.0:
                profile_pts.append([u_val, max(z_left, z_right), sh_left or sh_right])
            else:
                # Svislý skok (stěna kapsy nebo schod) -> vložíme oba body v přesném pořadí (horní -> dolní nebo dolní -> horní)
                profile_pts.append([u_val, z_left, True])
                profile_pts.append([u_val, z_right, True])
        elif z_left > -1e17:
            profile_pts.append([u_val, z_left, sh_left])
        elif z_right > -1e17:
            profile_pts.append([u_val, z_right, sh_right])

    if len(profile_pts) < 2:
        return []

    # Odstranění kolineárních mezibodů na rovných úsecích (stejně jako u Z-slicingu)
    cleaned = [profile_pts[0]]
    for i in range(1, len(profile_pts) - 1):
        p_prev = Vector((cleaned[-1][0], cleaned[-1][1]))
        p_curr = Vector((profile_pts[i][0], profile_pts[i][1]))
        p_next = Vector((profile_pts[i + 1][0], profile_pts[i + 1][1]))
        v1 = p_curr - p_prev
        v2 = p_next - p_curr
        is_col = False
        if v1.length > 1e-8 and v2.length > 1e-8:
            if abs(v1.normalized().cross(v2.normalized())) < 1e-3:
                is_col = True
        if not is_col:
            cleaned.append(profile_pts[i])
    cleaned.append(profile_pts[-1])

    # 2D ofset otevřeného profilu v rovině (U, Z) o poloměr nástroje tool_r s ořezem (trimming) kapes
    m = len(cleaned)
    raw_offset_lines = []
    for i in range(m - 1):
        p0 = Vector((cleaned[i][0], cleaned[i][1]))
        p1 = Vector((cleaned[i + 1][0], cleaned[i + 1][1]))
        d = p1 - p0
        if d.length < 1e-8:
            continue
        d.normalize()
        # Vnější normála mířící vzhůru/ven z materiálu pro profil zleva doprava
        n_vec = Vector((-d.y, d.x))
        raw_offset_lines.append((p0 + n_vec * tool_r, p1 + n_vec * tool_r, d, n_vec, cleaned[i][2], cleaned[i + 1][2]))

    if not raw_offset_lines:
        return []

    off_pts = []
    sharp_idx = set()

    # Najdeme spodní základnu Z modelu pro sjetí bočních stěn obrobku až dolů
    z_base_min = min(v.co.z for v in bm.verts)

    # První bod: začneme dole na základně z_base_min odsazené o tool_r a vyjedeme po vnější stěně nahoru
    first_p0, _, first_d, _, _, _ = raw_offset_lines[0]
    p_start = first_p0 - Vector((tool_r, 0.0))
    if p_start.y > z_base_min + tol * 5.0:
        off_pts.append([p_start.x, z_base_min])
        sharp_idx.add(0)
    off_pts.append([p_start.x, p_start.y])
    sharp_idx.add(len(off_pts) - 1)

    # Vnitřní uzly: průsečík sousedních odsazených úseček (zabrání zajíždění do svislých stěn kapsy!)
    for i in range(len(raw_offset_lines) - 1):
        a0, a1, da, na, _, sh_a = raw_offset_lines[i]
        b0, b1, db, nb, sh_b, _ = raw_offset_lines[i + 1]
        ang = na.angle(nb) if (na.length > 1e-8 and nb.length > 1e-8) else 0.0
        is_sh_node = sh_a or sh_b or (ang >= sharp_angle_rad)

        cross = da.x * db.y - da.y * db.x
        if abs(cross) > 1e-5:
            diff = b0 - a1
            t = (diff.x * db.y - diff.y * db.x) / cross
            # Omezíme přehnané protažení v ostrých špičkách
            if abs(t) <= tool_r * 2.5:
                p_inter = a1 + da * t
            else:
                p_inter = (a1 + b0) * 0.5
        else:
            p_inter = (a1 + b0) * 0.5

        # Pokud se svislá stěna v kapse přetočila (p_inter.x < předchozí bod), srovnáme X
        if p_inter.x < off_pts[-1][0] - tol:
            p_inter.x = off_pts[-1][0]

        if is_sh_node:
            sharp_idx.add(len(off_pts))
        off_pts.append([p_inter.x, p_inter.y])

    # Poslední bod: vysuneme o poloměr nástroje za okraj obrobku a sjedeme po vnější stěně dolů na z_base_min
    _, last_p1, _, _, _, _ = raw_offset_lines[-1]
    p_end = last_p1 + Vector((tool_r, 0.0))
    sharp_idx.add(len(off_pts))
    off_pts.append([p_end.x, p_end.y])
    if p_end.y > z_base_min + tol * 5.0:
        sharp_idx.add(len(off_pts))
        off_pts.append([p_end.x, z_base_min])

    m = len(off_pts)

    # Výpočet Bézierových madel v rovině (U, Z) pro otevřený řetězec
    segs_3d = []
    for i in range(m - 1):
        A = off_pts[i]
        C = off_pts[i + 1]
        chord = math.hypot(C[0] - A[0], C[1] - A[1])
        if chord < tol:
            continue

        # Tečna v bodě A
        if i in sharp_idx or i == 0:
            t_a = Vector((C[0] - A[0], C[1] - A[1])).normalized()
        else:
            t_a = Vector((C[0] - off_pts[i - 1][0], C[1] - off_pts[i - 1][1]))
            t_a = t_a.normalized() if t_a.length > 1e-8 else Vector((C[0] - A[0], C[1] - A[1])).normalized()

        # Tečna v bodě C (směřující do C)
        if (i + 1) in sharp_idx or (i + 1) == m - 1:
            t_c = Vector((C[0] - A[0], C[1] - A[1])).normalized()
        else:
            t_c = Vector((off_pts[i + 2][0] - A[0], off_pts[i + 2][1] - A[1]))
            t_c = t_c.normalized() if t_c.length > 1e-8 else Vector((C[0] - A[0], C[1] - A[1])).normalized()

        h_len = min(chord * handle_ratio, chord * 0.45)
        M1_2d = [A[0] + t_a.x * h_len, A[1] + t_a.y * h_len]
        M2_2d = [C[0] - t_c.x * h_len, C[1] - t_c.y * h_len]

        if axis == 'X':
            p0_3 = [A[0], coord_val, A[1]]
            p1_3 = [C[0], coord_val, C[1]]
            m1_3 = [M1_2d[0], coord_val, M1_2d[1]]
            m2_3 = [M2_2d[0], coord_val, M2_2d[1]]
        else:
            p0_3 = [coord_val, A[0], A[1]]
            p1_3 = [coord_val, C[0], C[1]]
            m1_3 = [coord_val, M1_2d[0], M1_2d[1]]
            m2_3 = [coord_val, M2_2d[0], M2_2d[1]]

        segs_3d.append((p0_3, p1_3, m1_3, m2_3))

    return segs_3d


# ==============================================================================
# 4. VYTVOŘENÍ NATIVNÍ BLENDER BEZIER KŘIVKY S ATRIBUTY RYCHLOSTI
# ==============================================================================

def apply_feedrate_color_visualizer(tp_obj, feed_values, feed_min, feed_max, wire_radius):
    """
    Přidá na objekt křivky Geometry Nodes + materiál, který obarví dráhu
    podle lokální rychlosti posuvu (Modrá = pomalu v rozích -> Zelená -> Červená = max rychlost).
    """
    if not feed_values:
        return

    # 1. Vytvoření nebo aktualizace materiálu pro zobrazení rychlosti
    mat_name = "BEZCAM_Feedrate_Mat"
    mat = bpy.data.materials.get(mat_name)
    if not mat:
        mat = bpy.data.materials.new(name=mat_name)
        mat.use_nodes = True
        nodes = mat.node_tree.nodes
        links = mat.node_tree.links
        nodes.clear()

        out = nodes.new('ShaderNodeOutputMaterial')
        bsdf = nodes.new('ShaderNodeBsdfPrincipled')
        bsdf.inputs['Roughness'].default_value = 0.4
        if 'Emission Strength' in bsdf.inputs:
            bsdf.inputs['Emission Strength'].default_value = 0.6

        attr = nodes.new('ShaderNodeAttribute')
        attr.attribute_name = "feed_norm"

        ramp = nodes.new('ShaderNodeValToRGB')
        elts = ramp.color_ramp.elements
        # Posuneme rozsah na 0.4 .. 1.0, aby drát v modrých rozích (0.4) nezmizel na nulovou tloušťku
        elts[0].position = 0.40
        elts[0].color = (0.05, 0.25, 1.0, 1.0)   # Modrá (pomalý roh)
        elts[1].position = 1.00
        elts[1].color = (1.0, 0.08, 0.05, 1.0)   # Červená (plná rychlost)
        e_mid1 = elts.new(0.61)
        e_mid1.color = (0.0, 0.85, 0.85, 1.0)    # Tyrkysová (stěna)
        e_mid2 = elts.new(0.82)
        e_mid2.color = (0.15, 0.95, 0.15, 1.0)   # Zelená (hrubování)

        links.new(attr.outputs['Fac'], ramp.inputs['Fac'])
        links.new(ramp.outputs['Color'], bsdf.inputs['Base Color'])
        if 'Emission Color' in bsdf.inputs:
            links.new(ramp.outputs['Color'], bsdf.inputs['Emission Color'])
        links.new(bsdf.outputs['BSDF'], out.inputs['Surface'])

    # 2. Vytvoření Geometry Nodes sítě, která uloží normalizovanou rychlost z bp.radius do atributu `feed_norm`
    ng_name = "BEZCAM_Feedrate_GN_v2"
    ng = bpy.data.node_groups.get(ng_name)
    if not ng:
        ng = bpy.data.node_groups.new(ng_name, 'GeometryNodeTree')
        ng.interface.new_socket(name="Geometry", in_out='INPUT', socket_type='NodeSocketGeometry')
        ng.interface.new_socket(name="Geometry", in_out='OUTPUT', socket_type='NodeSocketGeometry')

        n_in = ng.nodes.new('NodeGroupInput')
        n_out = ng.nodes.new('NodeGroupOutput')

        n_rad = ng.nodes.new('GeometryNodeInputRadius')
        n_store = ng.nodes.new('GeometryNodeStoreNamedAttribute')
        n_store.data_type = 'FLOAT'
        n_store.domain = 'POINT'
        n_store.inputs['Name'].default_value = "feed_norm"

        n_c2m = ng.nodes.new('GeometryNodeCurveToMesh')
        n_circ = ng.nodes.new('GeometryNodeCurvePrimitiveCircle')
        n_circ.inputs['Resolution'].default_value = 8
        n_circ.inputs['Radius'].default_value = max(1e-5, wire_radius)

        n_set_mat = ng.nodes.new('GeometryNodeSetMaterial')
        n_set_mat.inputs['Material'].default_value = mat

        ng.links.new(n_in.outputs['Geometry'], n_store.inputs['Geometry'])
        ng.links.new(n_rad.outputs['Radius'], n_store.inputs['Value'])
        ng.links.new(n_store.outputs['Geometry'], n_c2m.inputs['Curve'])
        ng.links.new(n_circ.outputs['Curve'], n_c2m.inputs['Profile Curve'])
        ng.links.new(n_c2m.outputs['Mesh'], n_set_mat.inputs['Geometry'])
        ng.links.new(n_set_mat.outputs['Geometry'], n_out.inputs['Geometry'])
    else:
        for node in ng.nodes:
            if node.type == 'CURVE_PRIMITIVE_CIRCLE':
                node.inputs['Radius'].default_value = max(1e-5, wire_radius)

    tp_obj.data.bevel_depth = 0.0

    # Zápis normalizované rychlosti do bp.radius v rozsahu 0.4 .. 1.0 (drát tak nezmizí ani v nejpomalejším rohu)
    span = max(1e-5, feed_max - feed_min)
    norm_vals = [0.4 + 0.6 * max(0.0, min(1.0, (v - feed_min) / span)) for v in feed_values]

    if tp_obj.data.splines:
        bpts = tp_obj.data.splines[0].bezier_points
        n_pts = len(bpts)
        padded = (norm_vals + [norm_vals[-1]] * n_pts)[:n_pts]
        for idx in range(n_pts):
            bpts[idx].radius = padded[idx]

    mod = tp_obj.modifiers.get("FeedrateVisualizer")
    if not mod:
        mod = tp_obj.modifiers.new(name="FeedrateVisualizer", type='NODES')
    mod.node_group = ng


def build_bezier_toolpath_object(context, source_obj, settings, target_name=None):

    depsgraph = context.evaluated_depsgraph_get()
    eval_obj = source_obj.evaluated_get(depsgraph)
    mesh = eval_obj.to_mesh()

    bm = bmesh.new()
    bm.from_mesh(mesh)
    bm.transform(source_obj.matrix_world)
    bm.edges.ensure_lookup_table()
    bm.faces.ensure_lookup_table()

    sharp_edges = set()
    sharp_attr = bm.edges.layers.bool.get("sharp_edge")
    angle_limit = math.radians(settings.sharp_angle_deg)

    for edge in bm.edges:
        is_sh = False
        if sharp_attr and edge[sharp_attr]:
            is_sh = True
        elif len(edge.link_faces) == 2:
            if edge.calc_face_angle(0.0) >= angle_limit:
                is_sh = True
        elif len(edge.link_faces) == 1:
            is_sh = True
        if is_sh:
            sharp_edges.add(edge.index)

    zs = [v.co.z for v in bm.verts]
    if not zs:
        bm.free()
        eval_obj.to_mesh_clear()
        return None

    z_min, z_max = min(zs), max(zs)
    layer_h = settings.layer_height if settings.units_in_mm else (settings.layer_height / 1000.0)
    num_layers = max(1, int(math.floor((z_max - z_min) / max(1e-6, layer_h))))
    tol = 1e-3 if settings.units_in_mm else 1e-6

    curve_data = bpy.data.curves.new(name=f"{source_obj.name}_Toolpath", type='CURVE')
    curve_data.dimensions = '3D'
    curve_data.resolution_u = settings.curve_resolution
    curve_data.bevel_depth = settings.preview_radius if settings.units_in_mm else (settings.preview_radius / 1000.0)

    all_feed_from = []
    all_feed_to = []
    all_layer_idx = []
    all_is_hole = []

    is_additive = (settings.process_type == 'ADDITIVE')
    strategy = settings.mill_strategy if not is_additive else 'Z_CONTOUR'

    if strategy in ('X_RASTER', 'Y_RASTER'):
        scale = 1.0 if settings.units_in_mm else 0.001
        leave = settings.stock_to_leave * scale
        tool_d = (settings.tool_diameter + 2.0 * settings.stock_to_leave) * scale
        tool_r = tool_d * 0.5
        step = max(tol * 10.0, (settings.tool_diameter * scale) * (settings.mill_stepover / 100.0))
        xs_all = [v.co.x for v in bm.verts]
        ys_all = [v.co.y for v in bm.verts]

        axis_char = 'X' if strategy == 'X_RASTER' else 'Y'
        v_min = (min(ys_all) if axis_char == 'X' else min(xs_all)) + tol * 2.0
        v_max = (max(ys_all) if axis_char == 'X' else max(xs_all)) - tol * 2.0

        raster_coords = []
        cur_v = v_min
        while cur_v <= v_max + tol:
            raster_coords.append(cur_v)
            cur_v += step
        if raster_coords and abs(raster_coords[-1] - v_max) > tol * 5.0:
            raster_coords.append(v_max)

        # Krajní řádky posuneme vně o poloměr nástroje tool_r, aby fréza ofrézovala i boční stěny až po okraj
        raster_coords_with_offset = []
        for idx_rc, rc in enumerate(raster_coords):
            if idx_rc == 0:
                raster_coords_with_offset.append((rc, rc - tool_r))
            elif idx_rc == len(raster_coords) - 1:
                raster_coords_with_offset.append((rc, rc + tool_r))
            else:
                raster_coords_with_offset.append((rc, rc))

        scale_z = 1.0 if settings.units_in_mm else 0.001
        z_safe = z_max + max(layer_h * 2.0, 5.0 * scale_z)
        home_pt = [settings.home_x * scale_z, settings.home_y * scale_z, settings.home_z * scale_z]
        z_travel = max(home_pt[2], z_safe)

        master_segs = []
        master_layer_idx = []
        master_is_hole = []
        master_seg_types = []

        def add_rapid_r(p_a, p_b):
            if velikostvektoru(p_a, p_b) > tol:
                master_segs.append((p_a, p_b, p_a, p_b))
                master_layer_idx.append(0)
                master_is_hole.append(0)
                master_seg_types.append('RAPID')

        for r_idx, (c_slice, c_out) in enumerate(raster_coords_with_offset):
            is_border_row = (r_idx == 0 or r_idx == len(raster_coords_with_offset) - 1)
            raw_row_segs = slice_mesh_raster_line(
                bm, axis_char, c_slice, sharp_edges, tool_r, settings.handle_ratio, angle_limit, tol=tol
            )
            if not raw_row_segs:
                continue
            # U krajních řádků (přední a zadní stěna) objedeme celou boční stěnu čistě dole po základně z_min
            row_segs = []
            if is_border_row:
                u_first = raw_row_segs[0][0][0] if axis_char == 'X' else raw_row_segs[0][0][1]
                u_last = raw_row_segs[-1][1][0] if axis_char == 'X' else raw_row_segs[-1][1][1]
                u_mid1 = u_first + (u_last - u_first) * 0.333
                u_mid2 = u_first + (u_last - u_first) * 0.667
                if axis_char == 'X':
                    row_segs.append(([u_first, c_out, z_min], [u_last, c_out, z_min], [u_mid1, c_out, z_min], [u_mid2, c_out, z_min]))
                else:
                    row_segs.append(([c_out, u_first, z_min], [c_out, u_last, z_min], [c_out, u_mid1, z_min], [c_out, u_mid2, z_min]))
            else:
                for p0, p1, m1, m2 in raw_row_segs:
                    if axis_char == 'X':
                        row_segs.append(([p0[0], c_out, p0[2]], [p1[0], c_out, p1[2]], [m1[0], c_out, m1[2]], [m2[0], c_out, m2[2]]))
                    else:
                        row_segs.append(([c_out, p0[1], p0[2]], [c_out, p1[1], p1[2]], [c_out, m1[1], m1[2]], [c_out, m2[1], m2[2]]))
            # Zig-zag: liché řádky otočíme pro plynulé obrábění tam a zpět
            if r_idx % 2 == 1:
                rev_segs = []
                for p0, p1, m1, m2 in reversed(row_segs):
                    rev_segs.append((p1, p0, m2, m1))
                row_segs = rev_segs

            start_pt = row_segs[0][0]
            if not master_segs:
                h_up = [home_pt[0], home_pt[1], z_travel]
                s_up = [start_pt[0], start_pt[1], z_travel]
                add_rapid_r(home_pt, h_up)
                add_rapid_r(h_up, s_up)
                add_rapid_r(s_up, start_pt)
            else:
                prev_end = master_segs[-1][1]
                # Krátký přejezd na další řádek po povrchu nebo přes z_safe podle vzdálenosti
                if velikostvektoru(prev_end, start_pt) <= step * 2.5:
                    master_segs.append((prev_end, start_pt, prev_end, start_pt))
                    master_layer_idx.append(r_idx)
                    master_is_hole.append(0)
                    master_seg_types.append('ROUGH')
                else:
                    p_up = [prev_end[0], prev_end[1], z_safe]
                    s_up = [start_pt[0], start_pt[1], z_safe]
                    add_rapid_r(prev_end, p_up)
                    add_rapid_r(p_up, s_up)
                    add_rapid_r(s_up, start_pt)

            for s in row_segs:
                master_segs.append(s)
                master_layer_idx.append(r_idx)
                master_is_hole.append(0)
                master_seg_types.append('ROUGH')

        if master_segs:
            last_pt = master_segs[-1][1]
            l_up = [last_pt[0], last_pt[1], z_travel]
            h_up = [home_pt[0], home_pt[1], z_travel]
            add_rapid_r(last_pt, l_up)
            add_rapid_r(l_up, h_up)
            add_rapid_r(h_up, home_pt)

        # Rozdělení přejezdů (RAPID) i delších úseků v rastru na [rozjezd -> střed -> dojezd]
        sub_segs, sub_layer_idx, sub_is_hole, sub_seg_types = [], [], [], []
        min_split_len = 3.0 if settings.units_in_mm else 0.003
        for seg, li, ih, stp in zip(master_segs, master_layer_idx, master_is_hole, master_seg_types):
            p0, p1, m1, m2 = Vector(seg[0]), Vector(seg[1]), Vector(seg[2]), Vector(seg[3])
            chord = (p1 - p0).length
            is_straight = ((m1 - p0).length < tol * 5.0 and (m2 - p1).length < tol * 5.0) or \
                          ((m1 - (p0 + (p1 - p0) * 0.333)).length < tol * 5.0 and
                           (m2 - (p1 - (p1 - p0) * 0.333)).length < tol * 5.0)
            if is_straight and chord > min_split_len * 2.0:
                frac = 0.15 if stp == 'RAPID' else 0.25
                pa, pb = p0.lerp(p1, frac), p0.lerp(p1, 1.0 - frac)
                pts_chain = [p0, pa, pb, p1]
                for k in range(3):
                    a_k, b_k = pts_chain[k], pts_chain[k + 1]
                    if stp == 'RAPID':
                        sub_segs.append((list(a_k), list(b_k), list(a_k), list(b_k)))
                    else:
                        sub_segs.append((list(a_k), list(b_k), list(a_k.lerp(b_k, 0.333)), list(a_k.lerp(b_k, 0.667))))
                    sub_layer_idx.append(li)
                    sub_is_hole.append(ih)
                    sub_seg_types.append(stp)
            else:
                sub_segs.append(seg)
                sub_layer_idx.append(li)
                sub_is_hole.append(ih)
                sub_seg_types.append(stp)

        master_segs = sub_segs
        master_layer_idx = sub_layer_idx
        master_is_hole = sub_is_hole
        master_seg_types = sub_seg_types

        if master_segs:
            f_from_m, f_to_m = compute_segment_feedrates(
                master_segs, master_seg_types, settings.feed_max, settings.feed_corner_min, settings.accel_max, settings.units_in_mm
            )
            sp_master = curve_data.splines.new('BEZIER')
            sp_master.use_cyclic_u = False
            ns = len(master_segs)
            sp_master.bezier_points.add(ns)
            for i in range(ns):
                curr_s = master_segs[i]
                bp = sp_master.bezier_points[i]
                bp.co = Vector(curr_s[0])
                is_curr_rapid = (velikostvektoru(curr_s[0], curr_s[2]) < tol and velikostvektoru(curr_s[1], curr_s[3]) < tol)
                is_prev_rapid = (i > 0 and velikostvektoru(master_segs[i - 1][0], master_segs[i - 1][2]) < tol and velikostvektoru(master_segs[i - 1][1], master_segs[i - 1][3]) < tol)
                bp.handle_right = Vector(curr_s[0]) if is_curr_rapid else Vector(curr_s[2])
                bp.handle_left = Vector(curr_s[0]) if (i == 0 or is_prev_rapid) else Vector(master_segs[i - 1][3])
                bp.handle_left_type = 'FREE'
                bp.handle_right_type = 'FREE'
                all_feed_from.append(f_from_m[i])
                all_feed_to.append(f_to_m[i])
                all_layer_idx.append(master_layer_idx[i])
                all_is_hole.append(master_is_hole[i])

            last_s = master_segs[-1]
            bp_last = sp_master.bezier_points[ns]
            bp_last.co = Vector(last_s[1])
            bp_last.handle_left = Vector(last_s[3])
            bp_last.handle_right = Vector(last_s[1])
            bp_last.handle_left_type = 'FREE'
            bp_last.handle_right_type = 'FREE'

        bm.free()
        eval_obj.to_mesh_clear()

        tp_name = target_name if target_name else f"{source_obj.name}_Toolpath"
        if tp_name in bpy.data.objects:
            old_obj = bpy.data.objects[tp_name]
            old_data = old_obj.data
            old_obj.data = curve_data
            bpy.data.curves.remove(old_data)
            tp_obj = old_obj
        else:
            tp_obj = bpy.data.objects.new(tp_name, curve_data)
            context.collection.objects.link(tp_obj)

        tp_obj["process_type"] = settings.process_type
        tp_obj["units_in_mm"] = settings.units_in_mm
        if len(all_feed_from) > 0:
            tp_obj["feed_from"] = all_feed_from
            tp_obj["feed_to"] = all_feed_to
            tp_obj["layer_index"] = all_layer_idx
            tp_obj["is_hole"] = all_is_hole
            tp_obj["seg_types"] = list(master_seg_types)
            wire_r = settings.preview_radius if settings.units_in_mm else (settings.preview_radius / 1000.0)
            point_feeds = list(all_feed_from) + [all_feed_to[-1]]
            apply_feedrate_color_visualizer(tp_obj, point_feeds, settings.feed_corner_min, settings.feed_max, wire_r)
        return tp_obj

    hole_features = []
    island_features = []

    layer_heights = []
    if is_additive:
        for l_idx in range(num_layers):
            z_c = z_min + (l_idx + 0.5) * layer_h
            if z_c <= z_max:
                layer_heights.append((z_c, z_c))
    else:
        # Najdeme všechny skutečné hloubky vodorovných den kapes a schodů v meshi
        flat_z_levels = set()
        for f in bm.faces:
            if f.normal.z > 0.99:  # Vodorovné dno směřující vzhůru
                fz = f.verts[0].co.z
                if z_min + tol * 10.0 < fz < z_max - tol * 10.0:
                    flat_z_levels.add(round(fz, 4))

        # Sestavíme základní kroky po layer_h a vložíme mezi ně skutečná dna kapes
        raw_z = []
        z_step = z_max - layer_h
        while z_step > z_min + tol * 10.0:
            raw_z.append(z_step)
            z_step -= layer_h
        for fz in flat_z_levels:
            if all(abs(fz - rz) > tol * 20.0 for rz in raw_z):
                raw_z.append(fz)

        raw_z.sort(reverse=True)
        for z_val in raw_z:
            layer_heights.append((z_val + tol * 5.0, z_val))

        z_bottom_slice = min(z_max - tol * 2.0, z_min + tol * 10.0)
        layer_heights.append((z_bottom_slice, z_min))

    num_layers = len(layer_heights)

    for l_idx, (z_slice, z_cur) in enumerate(layer_heights):
        scale = 1.0 if settings.units_in_mm else 0.001
        raw_loops = slice_mesh_at_z(bm, z_slice, sharp_edges, tol=tol)

        for pts, sharp_set, is_hole in raw_loops:
            cx = sum(p[0] for p in pts) / len(pts)
            cy = sum(p[1] for p in pts) / len(pts)
            xs = [p[0] for p in pts]
            ys = [p[1] for p in pts]
            feat_r = 0.5 * max(max(xs) - min(xs), max(ys) - min(ys))

            # Vnitřní sloupek musí ležet uvnitř kapsy A MÍT MENŠÍ PLOCHU než tato kapsa (aby se neoznačil vnější obrys celé kostky!)
            is_inner_pillar = False
            my_abs_area = abs(signed_area_2d(pts))
            if not is_hole and not is_additive:
                is_inner_pillar = any(
                    o_hole and my_abs_area < abs(signed_area_2d(o_pts)) and point_in_poly_2d([cx, cy], o_pts)
                    for o_pts, _, o_hole in raw_loops
                )

            # Vnitřní sloupek patří logicky do kapsy (hole_features), ne do vnějšího obvodu kostky!
            feat_list = hole_features if (is_hole or is_inner_pillar) else island_features
            matched_feat = None
            best_dist = 1e9
            for f in feat_list:
                # Nikdy neslučujeme dvě smyčky ze STEJNÉ Z-vrstvy (soustředné drážky musí být oddělené přejezdem vrchem!)
                if f["layers"] and abs(f["layers"][-1][1] - z_cur) <= tol * 5.0:
                    continue
                d = math.hypot(f["cx"] - cx, f["cy"] - cy)
                if d <= abs(f["r"] - feat_r) + min(feat_r, f["r"]) * 0.35 + tol * 10.0 and d < best_dist:
                    best_dist = d
                    matched_feat = f

            if matched_feat is None:
                matched_feat = {"cx": cx, "cy": cy, "r": feat_r, "parent": None, "layers": []}
                feat_list.append(matched_feat)
            else:
                matched_feat["cx"] = cx
                matched_feat["cy"] = cy
                matched_feat["r"] = max(matched_feat["r"], feat_r)

            if not is_additive:
                parent_poly = matched_feat["parent"]
                if parent_poly:
                    projected_pts = []
                    for pt in pts:
                        is_in = point_in_poly_2d(pt, parent_poly)
                        if (is_hole and not is_in) or (not is_hole and is_in):
                            best_p = min(parent_poly, key=lambda pp: (pp[0] - pt[0]) ** 2 + (pp[1] - pt[1]) ** 2)
                            projected_pts.append([best_p[0], best_p[1], z_cur])
                        else:
                            projected_pts.append([pt[0], pt[1], z_cur])
                    pts = projected_pts
                matched_feat["parent"] = [list(p) for p in pts]

            if is_additive:
                base_segs = compute_bezier_handles_for_loop(
                    pts, sharp_set, z_cur, settings.handle_ratio, tol
                )
            else:
                n_p = len(pts)
                base_segs = []
                for idx_b in range(n_p):
                    p_a = pts[idx_b]
                    p_c = pts[(idx_b + 1) % n_p]
                    m_1 = [p_a[0] + (p_c[0] - p_a[0]) * 0.333, p_a[1] + (p_c[1] - p_a[1]) * 0.333, z_cur]
                    m_2 = [p_c[0] - (p_c[0] - p_a[0]) * 0.333, p_c[1] - (p_c[1] - p_a[1]) * 0.333, z_cur]
                    base_segs.append((p_a, p_c, m_1, m_2))
            if not base_segs:
                continue

            if is_additive:
                nozzle = settings.nozzle_diameter * scale
                first_offset = -nozzle * 0.5
                step = -nozzle * (settings.infill_stepover / 100.0)
                max_passes = 40
            else:
                tool_d = (settings.tool_diameter + 2.0 * settings.stock_to_leave) * scale
                first_offset = tool_d * 0.5
                step = (settings.tool_diameter * scale) * (settings.mill_stepover / 100.0)
                if is_hole:
                    xs = [p[0] for p in pts]
                    ys = [p[1] for p in pts]
                    pocket_r = 0.5 * min(max(xs) - min(xs), max(ys) - min(ys))
                    # Ignorujeme jen kapsu výrazně menší než nástroj (< 95 % poloměru nástroje)
                    if pocket_r < abs(first_offset) * 0.95:
                        continue
                    max_passes = min(40, max(1, int(math.ceil(pocket_r / max(1e-6, abs(step))))))
                else:
                    max_dist = settings.stock_offset * scale
                    max_passes = min(40, max(1, int(math.ceil(max_dist / max(1e-6, abs(step))))))

            orig_poly = [s[0] for s in base_segs]
            orig_area = signed_area_2d(orig_poly)

            dir_sign = 1.0
            tiny_step = tol * 5.0
            test_segs, _ = offset_bezier_segments(base_segs, sharp_set, tiny_step, round_corners=False)
            if test_segs:
                best_seg = max(test_segs, key=lambda s: math.hypot(s[1][0] - s[0][0], s[1][1] - s[0][1]))
                tp = [
                    (best_seg[0][0] + best_seg[1][0]) * 0.5,
                    (best_seg[0][1] + best_seg[1][1]) * 0.5,
                ]
                is_inside = point_in_poly_2d(tp, orig_poly)
                # Pro sloupek (is_inner_pillar) i vnější ostrov chceme jít VEN ze sloupku (want_inside = False)
                want_inside = is_additive if not is_hole else (not is_additive)
                if is_inside != want_inside:
                    dir_sign = -1.0


            # Sestavení všech validních průchodů pro tuto vrstvu (od 0 po max_passes)
            # Zjistíme, zda uvnitř této kapsy neleží vystouplý ostrůvek (other_is_hole == False uvnitř orig_poly)
            inner_islands = [
                o_pts for o_pts, _, o_hole in raw_loops
                if is_hole and not o_hole and point_in_poly_2d(o_pts[0], orig_poly)
            ]

            if is_inner_pillar:
                max_passes = 1

            pass_loops = []
            use_round = (not is_hole) and (not is_additive) and (not is_inner_pillar)
            for p_i in range(max_passes):
                off_val = (abs(first_offset) + p_i * abs(step)) * dir_sign
                s_loop, _ = offset_bezier_segments(base_segs, sharp_set, off_val, round_corners=use_round)
                if not s_loop:
                    break
                c_poly = [s[0] for s in s_loop]
                c_area = signed_area_2d(c_poly)
                if (orig_area > 0 and c_area <= tol) or (orig_area < 0 and c_area >= -tol):
                    break
                if pass_loops and len(s_loop) != len(pass_loops[0]):
                    break
                # Pokud se střed frézy v kapse přiblíží ke stěně vnitřního sloupku na méně než poloměr nástroje (first_offset), zastavíme!
                hit_island = False
                if inner_islands:
                    for isl in inner_islands:
                        # Kontrola, zda bod dráhy vlezl do sloupku NEBO je blíž než poloměr nástroje ke kterémukoli vrcholu/hraně sloupku
                        for pt in c_poly:
                            if point_in_poly_2d(pt, isl):
                                hit_island = True
                                break
                            min_d_isl = min(math.hypot(pt[0] - ip[0], pt[1] - ip[1]) for ip in isl)
                            if min_d_isl < abs(first_offset) * 1.35:
                                hit_island = True
                                break
                        if hit_island:
                            break
                if hit_island:
                    break
                pass_loops.append(s_loop)

            # Pokud se nástroj do kapsy vejde akorát na šířku, ale 1. ofset by smyčku zkolaboval, přidáme středový průchod
            if not pass_loops and is_hole and not is_additive:
                center_pt = [cx, cy, z_cur]
                eps_c = tol * 5.0
                c_loop = [
                    ([cx - eps_c, cy - eps_c, z_cur], [cx + eps_c, cy - eps_c, z_cur], [cx, cy - eps_c, z_cur], [cx, cy - eps_c, z_cur]),
                    ([cx + eps_c, cy - eps_c, z_cur], [cx + eps_c, cy + eps_c, z_cur], [cx + eps_c, cy, z_cur], [cx + eps_c, cy, z_cur]),
                    ([cx + eps_c, cy + eps_c, z_cur], [cx - eps_c, cy + eps_c, z_cur], [cx, cy + eps_c, z_cur], [cx, cy + eps_c, z_cur]),
                    ([cx - eps_c, cy + eps_c, z_cur], [cx - eps_c, cy - eps_c, z_cur], [cx - eps_c, cy, z_cur], [cx - eps_c, cy, z_cur]),
                ]
                pass_loops.append(c_loop)

            if pass_loops:
                matched_feat["layers"].append((l_idx, z_cur, pass_loops))

    def build_feature_spiral(layers_list):
        segs_out, idx_out, types_out = [], [], []
        total_l = len(layers_list)
        for pos, (l_idx, z_cur, pass_loops) in enumerate(layers_list):
            is_rev = (pos % 2 == 1)
            ordered = list(reversed(pass_loops)) if is_rev else pass_loops
            # Průchod indexu 0 v pass_loops je vždy těsně u stěny obrobku ('WALL')
            first_type = 'ROUGH' if (is_rev and len(ordered) > 1) else 'WALL'
            last_type = 'WALL' if (is_rev and len(ordered) > 1) else 'ROUGH'

            layer_segs = []
            layer_types = []
            if not segs_out:
                layer_segs.extend(ordered[0])
                layer_types.extend([first_type] * len(ordered[0]))
            else:
                p_prev_end = segs_out[-1][1]
                p_next_start = ordered[0][0][0]
                layer_segs.append((p_prev_end, p_next_start, p_prev_end, p_next_start))
                layer_types.append('WALL')
                layer_segs.extend(ordered[0])
                layer_types.extend([first_type] * len(ordered[0]))
            for p_i in range(1, len(ordered)):
                sa, sb = ordered[p_i - 1], ordered[p_i]
                m = len(sa)
                lens = [math.hypot(sa[k][1][0] - sa[k][0][0], sa[k][1][1] - sa[k][0][1]) for k in range(m)]
                tot = max(1e-7, sum(lens))
                acc = 0.0
                for k in range(m):
                    u0 = acc / tot
                    acc += lens[k]
                    u1 = acc / tot
                    um1, um2 = u0 + (u1 - u0) * 0.333, u0 + (u1 - u0) * 0.667
                    layer_segs.append((
                        [sa[k][0][d] * (1.0 - u0) + sb[k][0][d] * u0 for d in range(3)],
                        [sa[k][1][d] * (1.0 - u1) + sb[k][1][d] * u1 for d in range(3)],
                        [sa[k][2][d] * (1.0 - um1) + sb[k][2][d] * um1 for d in range(3)],
                        [sa[k][3][d] * (1.0 - um2) + sb[k][3][d] * um2 for d in range(3)],
                    ))
                    layer_types.append('ROUGH')
            if pos == total_l - 1 and len(ordered) > 1:
                layer_segs.extend(ordered[-1])
                layer_types.extend([last_type] * len(ordered[-1]))
            for s, tp in zip(layer_segs, layer_types):
                segs_out.append(s)
                idx_out.append(l_idx)
                types_out.append(tp)
        return segs_out, idx_out, types_out

    work_blocks = []
    for f in hole_features:
        f_segs, f_idxs, f_types = build_feature_spiral(f["layers"])
        if f_segs:
            work_blocks.append((f_segs, f_idxs, f_types, 1))
    for f in island_features:
        f_segs, f_idxs, f_types = build_feature_spiral(f["layers"])
        if f_segs:
            work_blocks.append((f_segs, f_idxs, f_types, 0))

    master_segs = []
    master_layer_idx = []
    master_is_hole = []
    master_seg_types = []

    scale_z = 1.0 if settings.units_in_mm else 0.001
    z_safe = z_max + max(layer_h * 2.0, 5.0 * scale_z)
    home_pt = [settings.home_x * scale_z, settings.home_y * scale_z, settings.home_z * scale_z]
    z_travel = max(home_pt[2], z_safe)

    def append_rapid_move(p_from, p_to):
        if velikostvektoru(p_from, p_to) > tol:
            master_segs.append((p_from, p_to, p_from, p_to))
            master_layer_idx.append(0)
            master_is_hole.append(0)
            master_seg_types.append('RAPID')

    if work_blocks:
        first_pt = work_blocks[0][0][0][0]
        h_up = [home_pt[0], home_pt[1], z_travel]
        f_up = [first_pt[0], first_pt[1], z_travel]
        append_rapid_move(home_pt, h_up)
        append_rapid_move(h_up, f_up)
        append_rapid_move(f_up, first_pt)

        for b_idx, (b_segs, b_idxs, b_types, b_hole) in enumerate(work_blocks):
            if b_idx > 0:
                p_end = master_segs[-1][1]
                p_start = b_segs[0][0]
                p_up = [p_end[0], p_end[1], z_safe]
                p_over = [p_start[0], p_start[1], z_safe]
                append_rapid_move(p_end, p_up)
                append_rapid_move(p_up, p_over)
                append_rapid_move(p_over, p_start)

            for s, li, tp in zip(b_segs, b_idxs, b_types):
                master_segs.append(s)
                master_layer_idx.append(li)
                master_is_hole.append(b_hole)
                master_seg_types.append(tp)

        last_pt = master_segs[-1][1]
        l_up = [last_pt[0], last_pt[1], z_travel]
        h_up = [home_pt[0], home_pt[1], z_travel]
        append_rapid_move(last_pt, l_up)
        append_rapid_move(l_up, h_up)
        append_rapid_move(h_up, home_pt)

    # Rozdělení dlouhých rovných segmentů na [nájezd -> střed -> dojezd], aby se na rovince projevilo zrychlení a brzdění
    sub_segs = []
    sub_layer_idx = []
    sub_is_hole = []
    sub_seg_types = []
    min_split_len = 4.0 if settings.units_in_mm else 0.004

    for seg, li, ih, stp in zip(master_segs, master_layer_idx, master_is_hole, master_seg_types):
        p0, p1, m1, m2 = Vector(seg[0]), Vector(seg[1]), Vector(seg[2]), Vector(seg[3])
        chord = (p1 - p0).length
        is_straight = ((m1 - p0).length < tol * 5.0 and (m2 - p1).length < tol * 5.0) or \
                      ((m1 - (p0 + (p1 - p0) * 0.333)).length < tol * 5.0 and
                       (m2 - (p1 - (p1 - p0) * 0.333)).length < tol * 5.0)
        if is_straight and chord > min_split_len * 2.0:
            frac = 0.15 if stp == 'RAPID' else 0.25
            pa = p0.lerp(p1, frac)
            pb = p0.lerp(p1, 1.0 - frac)
            pts_chain = [p0, pa, pb, p1]
            for k in range(3):
                a_k, b_k = pts_chain[k], pts_chain[k + 1]
                if stp == 'RAPID':
                    sub_segs.append((list(a_k), list(b_k), list(a_k), list(b_k)))
                else:
                    m1_k = a_k.lerp(b_k, 0.333)
                    m2_k = a_k.lerp(b_k, 0.667)
                    sub_segs.append((list(a_k), list(b_k), list(m1_k), list(m2_k)))
                sub_layer_idx.append(li)
                sub_is_hole.append(ih)
                sub_seg_types.append(stp)
        else:
            sub_segs.append(seg)
            sub_layer_idx.append(li)
            sub_is_hole.append(ih)
            sub_seg_types.append(stp)

    master_segs = sub_segs
    master_layer_idx = sub_layer_idx
    master_is_hole = sub_is_hole
    master_seg_types = sub_seg_types

    # Zápis celé jediné spojité 3D křivky přes všechny vrstvy
    if master_segs:
        f_from_m, f_to_m = compute_segment_feedrates(
            master_segs, master_seg_types, settings.feed_max, settings.feed_corner_min, settings.accel_max, settings.units_in_mm
        )
        sp_master = curve_data.splines.new('BEZIER')
        sp_master.use_cyclic_u = False
        ns = len(master_segs)
        sp_master.bezier_points.add(ns)

        for i in range(ns):
            curr_s = master_segs[i]
            bp = sp_master.bezier_points[i]
            bp.co = Vector(curr_s[0])
            # Pokud je segment přejezd (M1 == A a M2 == C), vynulujeme madlo v uzlu, aby nevznikala očka
            is_curr_rapid = (velikostvektoru(curr_s[0], curr_s[2]) < tol and velikostvektoru(curr_s[1], curr_s[3]) < tol)
            is_prev_rapid = (i > 0 and velikostvektoru(master_segs[i - 1][0], master_segs[i - 1][2]) < tol and velikostvektoru(master_segs[i - 1][1], master_segs[i - 1][3]) < tol)

            bp.handle_right = Vector(curr_s[0]) if is_curr_rapid else Vector(curr_s[2])
            bp.handle_left = Vector(curr_s[0]) if (i == 0 or is_prev_rapid) else Vector(master_segs[i - 1][3])
            bp.handle_left_type = 'FREE'
            bp.handle_right_type = 'FREE'
            all_feed_from.append(f_from_m[i])
            all_feed_to.append(f_to_m[i])
            all_layer_idx.append(master_layer_idx[i])
            all_is_hole.append(master_is_hole[i])

        last_s = master_segs[-1]
        bp_last = sp_master.bezier_points[ns]
        bp_last.co = Vector(last_s[1])
        bp_last.handle_left = Vector(last_s[3])
        bp_last.handle_right = Vector(last_s[1])
        bp_last.handle_left_type = 'FREE'
        bp_last.handle_right_type = 'FREE'

    bm.free()
    eval_obj.to_mesh_clear()

    tp_name = target_name if target_name else f"{source_obj.name}_Toolpath"
    if tp_name in bpy.data.objects:
        old_obj = bpy.data.objects[tp_name]
        old_data = old_obj.data
        old_obj.data = curve_data
        bpy.data.curves.remove(old_data)
        tp_obj = old_obj
    else:
        tp_obj = bpy.data.objects.new(tp_name, curve_data)
        context.collection.objects.link(tp_obj)

    tp_obj["process_type"] = settings.process_type
    tp_obj["units_in_mm"] = settings.units_in_mm
    if len(all_feed_from) > 0:
        tp_obj["feed_from"] = all_feed_from
        tp_obj["feed_to"] = all_feed_to
        tp_obj["layer_index"] = all_layer_idx
        tp_obj["is_hole"] = all_is_hole
        tp_obj["seg_types"] = list(master_seg_types)

        wire_r = settings.preview_radius if settings.units_in_mm else (settings.preview_radius / 1000.0)
        point_feeds = list(all_feed_from) + [all_feed_to[-1]]
        apply_feedrate_color_visualizer(tp_obj, point_feeds, settings.feed_corner_min, settings.feed_max, wire_r)

    return tp_obj


# ==============================================================================
# 5. UI PANEL, NASTAVENÍ A OPERÁTORY (MILL / PRINT + TOGGLE)
# ==============================================================================

class BEZCAM_PG_Operation(PropertyGroup):
    name: StringProperty(name="Operation Name", default="Operation")
    enabled: BoolProperty(name="Enabled", default=True)
    toolpath_obj_name: StringProperty(name="Generated Curve Name", default="")

    process_type: EnumProperty(
        name="Technology",
        items=[
            ('ADDITIVE', "Additive (Print)", "Fill inside islands (bottom-up)", 'MOD_BUILD', 0),
            ('SUBTRACTIVE', "Subtractive (Mill)", "Cut around islands (top-down)", 'MOD_BOOLEAN', 1),
        ],
        default='SUBTRACTIVE',
    )
    nozzle_diameter: FloatProperty(name="Nozzle / Line Width (mm)", default=0.4, min=0.05, max=10.0)
    infill_stepover: FloatProperty(name="Inner Spiral Stepover (%)", default=100.0, min=10.0, max=300.0)
    mill_strategy: EnumProperty(
        name="Strategy",
        items=[
            ('Z_CONTOUR', "Z-Contour / Spiral", "2.5D horizontal slices with spiral pockets and contours"),
            ('X_RASTER', "X-Raster", "Parallel passes along X axis (XZ profile smoothing)"),
            ('Y_RASTER', "Y-Raster", "Parallel passes along Y axis (YZ profile smoothing)"),
        ],
        default='Z_CONTOUR',
    )
    tool_diameter: FloatProperty(name="Tool Diameter (mm)", default=6.0, min=0.1, max=100.0)
    stock_to_leave: FloatProperty(name="Stock to Leave (mm)", default=0.0, min=0.0, max=50.0)
    mill_stepover: FloatProperty(name="Spiral / Raster Stepover (%)", default=40.0, min=5.0, max=100.0)
    stock_offset: FloatProperty(name="Stock Boundary Offset (mm)", default=10.0, min=0.0, max=500.0)
    home_x: FloatProperty(name="Home X (mm)", default=0.0)
    home_y: FloatProperty(name="Home Y (mm)", default=0.0)
    home_z: FloatProperty(name="Home Z (mm)", default=50.0)

    layer_height: FloatProperty(name="Layer / Stepdown (mm)", default=2.0, min=0.05, max=100.0)
    units_in_mm: BoolProperty(name="Scene Scale is 1 BU = 1 mm", default=True)
    handle_ratio: FloatProperty(name="Bezier Smoothness Ratio", default=0.375, min=0.0, max=0.5)
    sharp_angle_deg: FloatProperty(name="Auto Sharp Angle (deg)", default=35.0, min=1.0, max=180.0)
    curve_resolution: IntProperty(name="Spline Preview Res", default=12, min=1, max=64)
    preview_radius: FloatProperty(name="Wire Thickness (mm)", default=0.15, min=0.0, max=5.0)

    feed_max: FloatProperty(name="Max Feedrate (mm/min)", default=3000.0, min=10.0, max=50000.0)
    feed_corner_min: FloatProperty(name="Sharp Corner Feed (mm/min)", default=300.0, min=1.0, max=10000.0)
    accel_max: FloatProperty(name="Max Corner Accel (mm/s²)", default=500.0, min=10.0, max=20000.0)

    gcode_dialect: EnumProperty(
        name="Postprocessor",
        items=[
            ('GRBL', "GRBL / FluidNC", "Standard hobby & router G-code (G21 G90 G17)"),
            ('LINUXCNC', "LinuxCNC / Mach3", "LinuxCNC / Mach3 dialect with G64 blending"),
            ('FANUC', "Fanuc / Haas (ISO)", "Industrial ISO G-code with line numbers and H/D offsets"),
        ],
        default='GRBL',
    )
    gcode_curve_mode: EnumProperty(
        name="Curve Output",
        items=[
            ('G1', "G1 (Linearize + Feed Interp)", "Adaptive line segments with smooth F interpolation (100% compatible)"),
            ('G5', "G5 (Cubic Bezier Spline)", "Native G5 I J P Q cubic splines (LinuxCNC / Marlin)"),
        ],
        default='G1',
    )
    spindle_rpm: IntProperty(name="Spindle RPM (S)", default=12000, min=0, max=100000)
    plunge_feed: FloatProperty(name="Plunge Feed Fz (mm/min)", default=400.0, min=10.0, max=20000.0)
    tool_number: IntProperty(name="Tool Number (T)", default=1, min=1, max=99)
    linearize_tol: FloatProperty(name="Linearize Tol (mm)", default=0.02, min=0.001, max=1.0)


class BEZCAM_PG_Settings(PropertyGroup):
    # --- Bezpečnostní profil stroje a geometrie vřetene ---
    mach_x_min: FloatProperty(name="X Min (mm)", default=-300.0)
    mach_x_max: FloatProperty(name="X Max (mm)", default=300.0)
    mach_y_min: FloatProperty(name="Y Min (mm)", default=-300.0)
    mach_y_max: FloatProperty(name="Y Max (mm)", default=300.0)
    mach_z_min: FloatProperty(name="Z Min / Table (mm)", default=-20.0)
    mach_z_max: FloatProperty(name="Z Max (mm)", default=150.0)

    mach_max_feed_xy: FloatProperty(name="Machine Max XY Feed (mm/min)", default=6000.0, min=10.0)
    mach_max_feed_z: FloatProperty(name="Machine Max Z Plunge (mm/min)", default=1500.0, min=10.0)
    mach_max_rpm: IntProperty(name="Machine Max RPM", default=24000, min=100)

    tool_stickout: FloatProperty(name="Tool Stickout / Flute+Shank (mm)", default=50.0, min=1.0, max=500.0)
    spindle_radius: FloatProperty(name="Spindle / Collet Radius (mm)", default=40.0, min=1.0, max=300.0)

    process_type: EnumProperty(
        name="Technology",
        items=[
            ('ADDITIVE', "Additive (Print)", "Fill inside islands (bottom-up)", 'MOD_BUILD', 0),
            ('SUBTRACTIVE', "Subtractive (Mill)", "Cut around islands (top-down)", 'MOD_BOOLEAN', 1),
        ],
        default='SUBTRACTIVE',
    )
    nozzle_diameter: FloatProperty(name="Nozzle / Line Width (mm)", default=0.4, min=0.05, max=10.0)
    infill_stepover: FloatProperty(name="Inner Spiral Stepover (%)", default=100.0, min=10.0, max=300.0)
    mill_strategy: EnumProperty(
        name="Strategy",
        items=[
            ('Z_CONTOUR', "Z-Contour / Spiral", "2.5D horizontal slices with spiral pockets and contours"),
            ('X_RASTER', "X-Raster", "Parallel passes along X axis (XZ profile smoothing)"),
            ('Y_RASTER', "Y-Raster", "Parallel passes along Y axis (YZ profile smoothing)"),
        ],
        default='Z_CONTOUR',
    )
    tool_diameter: FloatProperty(name="Tool Diameter (mm)", default=6.0, min=0.1, max=100.0)
    stock_to_leave: FloatProperty(name="Stock to Leave (mm)", default=0.0, min=0.0, max=50.0)
    mill_stepover: FloatProperty(name="Spiral / Raster Stepover (%)", default=40.0, min=5.0, max=100.0)
    stock_offset: FloatProperty(name="Stock Boundary Offset (mm)", default=10.0, min=0.0, max=500.0)
    home_x: FloatProperty(name="Home X (mm)", default=0.0)
    home_y: FloatProperty(name="Home Y (mm)", default=0.0)
    home_z: FloatProperty(name="Home Z (mm)", default=50.0)

    layer_height: FloatProperty(name="Layer / Stepdown (mm)", default=2.0, min=0.05, max=100.0)
    units_in_mm: BoolProperty(name="Scene Scale is 1 BU = 1 mm", default=True)
    handle_ratio: FloatProperty(name="Bezier Smoothness Ratio", default=0.375, min=0.0, max=0.5)
    sharp_angle_deg: FloatProperty(name="Auto Sharp Angle (deg)", default=35.0, min=1.0, max=180.0)
    curve_resolution: IntProperty(name="Spline Preview Res", default=12, min=1, max=64)
    preview_radius: FloatProperty(name="Wire Thickness (mm)", default=0.15, min=0.0, max=5.0)

    feed_max: FloatProperty(name="Max Feedrate (mm/min)", default=3000.0, min=10.0, max=50000.0)
    feed_corner_min: FloatProperty(name="Sharp Corner Feed (mm/min)", default=300.0, min=1.0, max=10000.0)
    accel_max: FloatProperty(name="Max Corner Accel (mm/s²)", default=500.0, min=10.0, max=20000.0)
    replace_previous: BoolProperty(name="Replace Existing Toolpath", default=True)

    gcode_dialect: EnumProperty(
        name="Postprocessor",
        items=[
            ('GRBL', "GRBL / FluidNC", "Standard hobby & router G-code (G21 G90 G17)"),
            ('LINUXCNC', "LinuxCNC / Mach3", "LinuxCNC / Mach3 dialect with G64 blending"),
            ('FANUC', "Fanuc / Haas (ISO)", "Industrial ISO G-code with line numbers and H/D offsets"),
        ],
        default='GRBL',
    )
    gcode_curve_mode: EnumProperty(
        name="Curve Output",
        items=[
            ('G1', "G1 (Linearize + Feed Interp)", "Adaptive line segments with smooth F interpolation (100% compatible)"),
            ('G5', "G5 (Cubic Bezier Spline)", "Native G5 I J P Q cubic splines (LinuxCNC / Marlin)"),
        ],
        default='G1',
    )
    spindle_rpm: IntProperty(name="Spindle RPM (S)", default=12000, min=0, max=100000)
    plunge_feed: FloatProperty(name="Plunge Feed Fz (mm/min)", default=400.0, min=10.0, max=20000.0)
    tool_number: IntProperty(name="Tool Number (T)", default=1, min=1, max=99)
    linearize_tol: FloatProperty(name="Linearize Tol (mm)", default=0.02, min=0.001, max=1.0)


def get_target_mesh_and_op(context):
    obj = context.active_object
    if not obj:
        return None, None, -1
    if obj.type != 'MESH' and obj.parent and obj.parent.type == 'MESH':
        obj = obj.parent
    if obj.type != 'MESH':
        return None, None, -1
    idx = obj.bezcam_op_index
    if 0 <= idx < len(obj.bezcam_ops):
        return obj, obj.bezcam_ops[idx], idx
    return obj, None, -1


class BEZCAM_OT_AddOperation(Operator):
    bl_idname = "object.bezcam_add_op"
    bl_label = "Add Toolpath Operation"
    bl_options = {'REGISTER', 'UNDO'}

    def execute(self, context):
        obj = context.active_object
        if not obj or obj.type != 'MESH':
            self.report({'WARNING'}, "Select a Mesh object first.")
            return {'CANCELLED'}
        op = obj.bezcam_ops.add()
        op_num = len(obj.bezcam_ops)
        op.name = f"Op {op_num} - Z-Contour"
        op.toolpath_obj_name = f"{obj.name}_Op{op_num}_Toolpath"
        obj.bezcam_op_index = op_num - 1
        return {'FINISHED'}


class BEZCAM_OT_RemoveOperation(Operator):
    bl_idname = "object.bezcam_remove_op"
    bl_label = "Remove Toolpath Operation"
    bl_options = {'REGISTER', 'UNDO'}

    def execute(self, context):
        obj, op, idx = get_target_mesh_and_op(context)
        if not obj or not op:
            return {'CANCELLED'}
        if op.toolpath_obj_name and op.toolpath_obj_name in bpy.data.objects:
            tp_obj = bpy.data.objects[op.toolpath_obj_name]
            tp_data = tp_obj.data
            bpy.data.objects.remove(tp_obj, do_unlink=True)
            if tp_data and tp_data.users == 0:
                bpy.data.curves.remove(tp_data)
        obj.bezcam_ops.remove(idx)
        obj.bezcam_op_index = max(0, min(idx, len(obj.bezcam_ops) - 1))
        return {'FINISHED'}


class BEZCAM_OT_ToggleOpVisibility(Operator):
    bl_idname = "object.bezcam_toggle_op_vis"
    bl_label = "Toggle Operation Visibility"

    op_index: IntProperty(default=-1)

    def execute(self, context):
        obj = context.active_object
        if not obj:
            return {'CANCELLED'}
        if obj.type != 'MESH' and obj.parent and obj.parent.type == 'MESH':
            obj = obj.parent
        idx = self.op_index if self.op_index >= 0 else obj.bezcam_op_index
        if 0 <= idx < len(obj.bezcam_ops):
            op = obj.bezcam_ops[idx]
            tp_obj = bpy.data.objects.get(op.toolpath_obj_name)
            if tp_obj:
                new_hide = not tp_obj.hide_get()
                tp_obj.hide_set(new_hide)
                tp_obj.hide_viewport = new_hide
        return {'FINISHED'}


class BEZCAM_OT_GenerateToolpath(Operator):
    bl_idname = "object.bezcam_generate"
    bl_label = "Generate Active Operation"
    bl_options = {'REGISTER', 'UNDO'}

    def execute(self, context):
        obj, op, idx = get_target_mesh_and_op(context)
        if not obj:
            self.report({'WARNING'}, "Select a Mesh object first.")
            return {'CANCELLED'}

        # Pokud ještě neexistuje žádná operace, automaticky vytvoříme první
        if not op:
            op = obj.bezcam_ops.add()
            op.name = "Op 1 - Z-Contour"
            op.toolpath_obj_name = f"{obj.name}_Op1_Toolpath"
            obj.bezcam_op_index = 0
            idx = 0

        if not op.toolpath_obj_name:
            op.toolpath_obj_name = f"{obj.name}_Op{idx + 1}_Toolpath"

        tp_obj = build_bezier_toolpath_object(context, obj, op, target_name=op.toolpath_obj_name)
        if not tp_obj:
            self.report({'WARNING'}, "No valid slices generated.")
            return {'CANCELLED'}

        tp_obj.parent = obj
        tp_obj.matrix_parent_inverse = obj.matrix_world.inverted()
        self.report({'INFO'}, f"Generated '{tp_obj.name}'.")
        return {'FINISHED'}


def eval_cubic_bezier(p0, m1, m2, p1, t):
    u = 1.0 - t
    return (
        u * u * u * p0 +
        3.0 * u * u * t * m1 +
        3.0 * u * t * t * m2 +
        t * t * t * p1
    )


def subdivide_bezier_adaptive(p0, m1, m2, p1, tol_mm):
    """Vrátí seznam (t, Vector) pro adaptivní dělení kubického Béziera s odchylkou menší než tol_mm."""
    chord = (p1 - p0).length
    ctrl_len = (m1 - p0).length + (m2 - m1).length + (p1 - m2).length
    if (ctrl_len - chord) <= tol_mm or chord < tol_mm * 2.0:
        return [(1.0, p1)]

    steps = max(2, min(64, int(math.ceil(math.sqrt(max(0.0, ctrl_len - chord) / max(1e-5, tol_mm)) * 2.0))))
    pts = []
    for k in range(1, steps + 1):
        t = k / float(steps)
        pts.append((t, eval_cubic_bezier(p0, m1, m2, p1, t)))
    return pts


def generate_gcode_lines(tp_obj, settings):
    """Vygeneruje seznam řádků G-kódu z objektu Bezierovy dráhy."""
    if not tp_obj or tp_obj.type != 'CURVE' or not tp_obj.data.splines:
        return []

    sp = tp_obj.data.splines[0]
    bpts = sp.bezier_points
    if len(bpts) < 2:
        return []

    units_in_mm = bool(tp_obj.get("units_in_mm", True))
    scale = 1.0 if units_in_mm else 1000.0

    feed_from = list(tp_obj.get("feed_from", []))
    feed_to = list(tp_obj.get("feed_to", []))
    seg_types = list(tp_obj.get("seg_types", []))

    dialect = settings.gcode_dialect
    curve_mode = settings.gcode_curve_mode
    rpm = settings.spindle_rpm
    plunge_f = settings.plunge_feed
    tool_num = settings.tool_number
    tol_mm = settings.linearize_tol

    lines = []
    # --- HLAVIČKA PODLE DIALEKTU ---
    if dialect == 'FANUC':
        lines.append("%")
        lines.append("O0001 (BEZCAM TOOLPATH)")
        lines.append("G21 G90 G17 G40 G49 G80")
        lines.append(f"T{tool_num:02d} M06")
        lines.append(f"G43 H{tool_num:02d}")
        if rpm > 0:
            lines.append(f"S{rpm} M03")
    elif dialect == 'LINUXCNC':
        lines.append("; Generated by Blender Toolpath Generator (LinuxCNC)")
        lines.append("G21 G90 G17 G40 G49 G80")
        lines.append("G64 P0.02")
        lines.append(f"T{tool_num} M6 G43")
        if rpm > 0:
            lines.append(f"S{rpm} M3")
    else:  # GRBL
        lines.append("; Generated by Blender Toolpath Generator (GRBL)")
        lines.append("G21 G90 G17")
        if rpm > 0:
            lines.append(f"M3 S{rpm}")

    # Přesun na počáteční bod
    p_init = bpts[0].co * scale
    lines.append(f"G0 X{p_init.x:.3f} Y{p_init.y:.3f} Z{p_init.z:.3f}")

    last_f = -1.0
    ns = len(bpts) - 1

    for i in range(ns):
        p0 = bpts[i].co * scale
        m1 = bpts[i].handle_right * scale
        m2 = bpts[i + 1].handle_left * scale
        p1 = bpts[i + 1].co * scale

        stype = seg_types[i] if i < len(seg_types) else 'ROUGH'
        f0 = feed_from[i] if i < len(feed_from) else settings.feed_max
        f1 = feed_to[i] if i < len(feed_to) else f0

        # 1. RYCHLOPOSUV (RAPID)
        if stype == 'RAPID':
            lines.append(f"G0 X{p1.x:.3f} Y{p1.y:.3f} Z{p1.z:.3f}")
            last_f = -1.0
            continue

        # 2. ZAVRTÁNÍ / KLESÁNÍ V OSE Z (Plunge)
        dz = p1.z - p0.z
        xy_dist = math.hypot(p1.x - p0.x, p1.y - p0.y)
        if dz < -1e-4 and xy_dist < 1e-3:
            f_cmd = f" F{plunge_f:.0f}" if abs(plunge_f - last_f) > 0.5 else ""
            lines.append(f"G1 X{p1.x:.3f} Y{p1.y:.3f} Z{p1.z:.3f}{f_cmd}")
            last_f = plunge_f
            continue

        # 3. NATIVNÍ KUBICKÝ BÉZIER SPLAJN (G5) - pouze pro rovinné XY segmenty
        is_flat_xy = (abs(dz) < 1e-4 and abs(m1.z - p0.z) < 1e-4 and abs(m2.z - p0.z) < 1e-4)
        is_line = ((m1 - p0.lerp(p1, 0.333)).length < 1e-3 and (m2 - p0.lerp(p1, 0.667)).length < 1e-3)

        if curve_mode == 'G5' and is_flat_xy and not is_line:
            # G5 používá relativní offsety I, J od počátečního bodu p0 a P, Q od koncového bodu p1
            i_off = m1.x - p0.x
            j_off = m1.y - p0.y
            p_off = m2.x - p1.x
            q_off = m2.y - p1.y
            f_avg = 0.5 * (f0 + f1)
            f_cmd = f" F{f_avg:.0f}" if abs(f_avg - last_f) > 1.0 else ""
            lines.append(f"G5 I{i_off:.3f} J{j_off:.3f} P{p_off:.3f} Q{q_off:.3f} X{p1.x:.3f} Y{p1.y:.3f}{f_cmd}")
            last_f = f_avg
        else:
            # 4. ADAPTIVNÍ LINEARIZACE NA G1 S INTERPOLACÍ RYCHLOSTI F
            sub_pts = subdivide_bezier_adaptive(p0, m1, m2, p1, tol_mm)
            for t_val, pt in sub_pts:
                f_cur = f0 + (f1 - f0) * t_val
                if dz < -1e-4:
                    f_cur = min(f_cur, plunge_f)
                f_cmd = f" F{f_cur:.0f}" if abs(f_cur - last_f) > 2.0 else ""
                lines.append(f"G1 X{pt.x:.3f} Y{pt.y:.3f} Z{pt.z:.3f}{f_cmd}")
                if f_cmd:
                    last_f = f_cur

    # --- PATIČKA PODLE DIALEKTU ---
    if dialect == 'FANUC':
        lines.append("M05")
        lines.append("G91 G28 Z0.")
        lines.append("G90")
        lines.append("M30")
        lines.append("%")
    else:
        lines.append("M5")
        lines.append("M30")

    if dialect == 'FANUC':
        # Přidáme číslování bloků N10, N20... pro průmyslové řídicí systémy
        numbered = []
        n_num = 10
        for ln in lines:
            if ln.startswith("%") or ln.startswith("O") or ln.startswith("("):
                numbered.append(ln)
            else:
                numbered.append(f"N{n_num} {ln}")
                n_num += 10
        return numbered

    return lines


class BEZCAM_OT_ExportGCode(Operator, ExportHelper):
    bl_idname = "object.bezcam_export_gcode"
    bl_label = "Export G-Code"
    bl_description = "Export generated Bezier toolpath to CNC G-code file"

    filename_ext = ".nc"
    filter_glob: StringProperty(
        default="*.nc;*.gcode;*.tap;*.ngc",
        options={'HIDDEN'},
    )

    def invoke(self, context, event):
        obj, op, _ = get_target_mesh_and_op(context)
        if not obj or not op:
            self.report({'WARNING'}, "Select a Mesh with an active toolpath operation.")
            return {'CANCELLED'}
        tp_obj = bpy.data.objects.get(op.toolpath_obj_name)
        if not tp_obj:
            self.report({'WARNING'}, "Generate toolpath for this operation first.")
            return {'CANCELLED'}
        safe_op_name = "".join(c if c.isalnum() or c in ('-', '_') else '_' for c in op.name)
        self.filepath = f"{obj.name}_{safe_op_name}.nc"
        context.window_manager.fileselect_add(self)
        return {'RUNNING_MODAL'}

    def execute(self, context):
        obj, op, _ = get_target_mesh_and_op(context)
        if not obj or not op:
            self.report({'ERROR'}, "Active operation not found.")
            return {'CANCELLED'}
        tp_obj = bpy.data.objects.get(op.toolpath_obj_name)
        if not tp_obj:
            self.report({'ERROR'}, "Toolpath object not found.")
            return {'CANCELLED'}

        gcode_lines = generate_gcode_lines(tp_obj, op)

        if not gcode_lines:
            self.report({'WARNING'}, "No G-code commands generated.")
            return {'CANCELLED'}

        with open(self.filepath, "w", encoding="utf-8") as f:
            f.write("\n".join(gcode_lines) + "\n")

        self.report({'INFO'}, f"Exported {len(gcode_lines)} lines to '{self.filepath}'.")
        return {'FINISHED'}


def run_safety_and_collision_check(context, source_obj, tp_obj, op_settings, mach_settings):
    """
    Blesková kontrola bezpečnosti (Soft Limits, kinematika stroje, 2D kolize vřetene ve výšce z + stickout
    a průjezd rapidů materiálem). Vrací (warnings_list, collision_points_3d).
    """
    warnings = []
    col_points = []

    if not tp_obj or tp_obj.type != 'CURVE' or not tp_obj.data.splines:
        return ["No toolpath curve found."], []

    sp = tp_obj.data.splines[0]
    bpts = sp.bezier_points
    if len(bpts) < 2:
        return ["Toolpath curve has fewer than 2 points."], []

    units_in_mm = bool(tp_obj.get("units_in_mm", True))
    to_mm = 1.0 if units_in_mm else 1000.0
    from_mm = 1.0 if units_in_mm else 0.001

    # 1. Kontrola kinematických limitů operace proti stroji
    if op_settings.feed_max > mach_settings.mach_max_feed_xy:
        warnings.append(f"Max Feed ({op_settings.feed_max:.0f}) exceeds machine XY limit ({mach_settings.mach_max_feed_xy:.0f} mm/min)!")
    if op_settings.plunge_feed > mach_settings.mach_max_feed_z:
        warnings.append(f"Plunge Feed ({op_settings.plunge_feed:.0f}) exceeds machine Z limit ({mach_settings.mach_max_feed_z:.0f} mm/min)!")
    if op_settings.spindle_rpm > mach_settings.mach_max_rpm:
        warnings.append(f"Spindle RPM ({op_settings.spindle_rpm}) exceeds machine limit ({mach_settings.mach_max_rpm} RPM)!")

    # Načtení BMesh obrobku pro 2D řezy
    depsgraph = context.evaluated_depsgraph_get()
    eval_obj = source_obj.evaluated_get(depsgraph)
    mesh = eval_obj.to_mesh()
    bm = bmesh.new()
    bm.from_mesh(mesh)
    bm.transform(source_obj.matrix_world)

    zs = [v.co.z for v in bm.verts]
    z_max_obj = max(zs) if zs else -1e9
    tol = 1e-3 if units_in_mm else 1e-6

    stickout_bu = mach_settings.tool_stickout * from_mm
    spindle_r_bu = mach_settings.spindle_radius * from_mm
    spindle_r2 = spindle_r_bu * spindle_r_bu

    # Předpočítáme 16 bodů po obvodu kružnice vřetene pro bleskový test
    circle_offsets = [
        (math.cos(2.0 * math.pi * k / 16.0) * spindle_r_bu,
         math.sin(2.0 * math.pi * k / 16.0) * spindle_r_bu)
        for k in range(16)
    ]

    # Cache 2D řezů podle zaokrouhlené Z výšky
    slice_cache = {}
    def get_slices_cached(z_h):
        key = round(z_h, 3)
        if key not in slice_cache:
            slice_cache[key] = slice_mesh_at_z(bm, z_h, set(), tol=tol)
        return slice_cache[key]

    def circle_hits_material_at_z(cx, cy, z_h):
        if z_h > z_max_obj - tol * 2.0:
            return False
        loops = get_slices_cached(z_h)
        if not loops:
            return False
        islands = [pts for pts, _, is_h in loops if not is_h]
        holes = [pts for pts, _, is_h in loops if is_h]
        if not islands:
            return False

        # Test středu + 16 bodů obvodu vřetene
        test_pts = [(cx, cy)] + [(cx + dx, cy + dy) for dx, dy in circle_offsets]
        for tx, ty in test_pts:
            in_isl = any(point_in_poly_2d([tx, ty], isl) for isl in islands)
            if in_isl:
                in_hole = any(point_in_poly_2d([tx, ty], hl) for hl in holes)
                if not in_hole:
                    return True

        # Test, zda některý vrchol materiálu neleží uvnitř kružnice vřetene (např. tenký vnitřní sloupek)
        for isl in islands:
            for vx, vy, _ in isl:
                if (vx - cx) ** 2 + (vy - cy) ** 2 < spindle_r2:
                    return True
        return False

    limit_hits = 0
    spindle_hits = 0
    rapid_hits = 0

    seg_types = list(tp_obj.get("seg_types", []))
    ns = len(bpts) - 1

    # Vzorkování podél celé křivky
    for i in range(ns):
        p0 = bpts[i].co
        m1 = bpts[i].handle_right
        m2 = bpts[i + 1].handle_left
        p1 = bpts[i + 1].co
        stype = seg_types[i] if i < len(seg_types) else 'ROUGH'

        # Počet kontrolních bodů na segmentu (2 pro rovinku, 5 pro oblouk)
        is_lin = ((m1 - p0).length < tol * 5.0 and (m2 - p1).length < tol * 5.0)
        steps = 2 if is_lin else 5

        for s in range(steps + 1):
            t = s / float(steps)
            pt = eval_cubic_bezier(p0, m1, m2, p1, t)
            x_mm, y_mm, z_mm = pt.x * to_mm, pt.y * to_mm, pt.z * to_mm

            # 2. Kontrola Soft Limits stroje
            if (x_mm < mach_settings.mach_x_min - 1e-3 or x_mm > mach_settings.mach_x_max + 1e-3 or
                y_mm < mach_settings.mach_y_min - 1e-3 or y_mm > mach_settings.mach_y_max + 1e-3 or
                z_mm < mach_settings.mach_z_min - 1e-3 or z_mm > mach_settings.mach_z_max + 1e-3):
                limit_hits += 1
                if len(col_points) < 300:
                    col_points.append((pt.x, pt.y, pt.z))

            # 3. Kontrola kolize vřetene ve výšce z + stickout
            z_spindle = pt.z + stickout_bu
            if z_spindle <= z_max_obj - tol * 2.0:
                if circle_hits_material_at_z(pt.x, pt.y, z_spindle):
                    spindle_hits += 1
                    if len(col_points) < 300:
                        col_points.append((pt.x, pt.y, z_spindle))

            # 4. Kontrola rychloposuvu (RAPID) skrz obrobek
            if stype == 'RAPID' and 0 < s < steps and pt.z <= z_max_obj - tol * 2.0:
                loops_r = get_slices_cached(pt.z)
                islands_r = [pts for pts, _, is_h in loops_r if not is_h]
                holes_r = [pts for pts, _, is_h in loops_r if is_h]
                if any(point_in_poly_2d([pt.x, pt.y], isl) for isl in islands_r) and not any(point_in_poly_2d([pt.x, pt.y], hl) for hl in holes_r):
                    rapid_hits += 1
                    if len(col_points) < 300:
                        col_points.append((pt.x, pt.y, pt.z))

    bm.free()
    eval_obj.to_mesh_clear()

    if limit_hits > 0:
        warnings.append(f"SOFT LIMITS EXCEEDED at {limit_hits} points (outside X/Y/Z work envelope)!")
    if spindle_hits > 0:
        warnings.append(f"SPINDLE/HOLDER COLLISION at {spindle_hits} points (stickout {mach_settings.tool_stickout:.1f} mm too short)!")
    if rapid_hits > 0:
        warnings.append(f"RAPID GOUGE at {rapid_hits} points (G0 move passes through stock)!")

    return warnings, col_points


class BEZCAM_OT_CheckCollisions(Operator):
    bl_idname = "object.bezcam_check_collisions"
    bl_label = "Check Collisions & Limits"
    bl_description = "Fast 2D slice check for spindle/holder collisions, rapid gouges, and machine soft limits"
    bl_options = {'REGISTER', 'UNDO'}

    def execute(self, context):
        obj, op, _ = get_target_mesh_and_op(context)
        if not obj or not op:
            self.report({'WARNING'}, "Select a Mesh with an active toolpath operation.")
            return {'CANCELLED'}
        tp_obj = bpy.data.objects.get(op.toolpath_obj_name)
        if not tp_obj:
            self.report({'WARNING'}, "Generate toolpath first before checking collisions.")
            return {'CANCELLED'}

        mach = context.scene.bezcam_props
        warnings, col_pts = run_safety_and_collision_check(context, obj, tp_obj, op, mach)

        # Vytvoříme nebo smažeme vizuální marker objekt s červenými body v místech kolize
        col_name = f"{op.toolpath_obj_name}_Collisions"
        if col_name in bpy.data.objects:
            old_c = bpy.data.objects[col_name]
            old_m = old_c.data
            bpy.data.objects.remove(old_c, do_unlink=True)
            if old_m and old_m.users == 0:
                bpy.data.meshes.remove(old_m)

        if col_pts:
            bm_c = bmesh.new()
            r_mark = (2.0 if op.units_in_mm else 0.002)
            for cx, cy, cz in col_pts:
                mat_loc = Vector((cx, cy, cz))
                res = bmesh.ops.create_icosphere(bm_c, subdivisions=1, radius=r_mark)
                for v in res["verts"]:
                    v.co += mat_loc
            m_col = bpy.data.meshes.new(col_name)
            bm_c.to_mesh(m_col)
            bm_c.free()

            mat_err_name = "BEZCAM_Collision_Mat"
            mat_err = bpy.data.materials.get(mat_err_name)
            if not mat_err:
                mat_err = bpy.data.materials.new(mat_err_name)
                mat_err.use_nodes = True
                bsdf = mat_err.node_tree.nodes.get("Principled BSDF")
                if bsdf:
                    bsdf.inputs["Base Color"].default_value = (1.0, 0.0, 0.0, 1.0)
                    if "Emission Color" in bsdf.inputs:
                        bsdf.inputs["Emission Color"].default_value = (1.0, 0.0, 0.0, 1.0)
                        bsdf.inputs["Emission Strength"].default_value = 2.0
            m_col.materials.append(mat_err)

            c_obj = bpy.data.objects.new(col_name, m_col)
            context.collection.objects.link(c_obj)
            c_obj.parent = obj
            c_obj.matrix_parent_inverse = obj.matrix_world.inverted()

        if warnings:
            self.report({'ERROR'}, " | ".join(warnings))
        else:
            self.report({'INFO'}, "SAFE: No spindle collisions, rapid gouges, or limit violations detected.")
        return {'FINISHED'}


class BEZCAM_OT_ToggleToolpath(Operator):
    bl_idname = "object.bezcam_toggle_visibility"
    bl_label = "Toggle Toolpath Visibility"

    def execute(self, context):
        obj = context.active_object
        if not obj:
            return {'CANCELLED'}
        base_name = obj.name.replace("_Toolpath", "")
        tp_obj = bpy.data.objects.get(f"{base_name}_Toolpath")
        if tp_obj:
            tp_obj.hide_set(not tp_obj.hide_get())
            tp_obj.hide_viewport = tp_obj.hide_get()
        return {'FINISHED'}


class BEZCAM_UL_Operations(UIList):
    def draw_item(self, context, layout, data, item, icon, active_data, active_propname, index):
        if self.layout_type in {'DEFAULT', 'COMPACT'}:
            row = layout.row(align=True)
            strat_icon = 'MOD_REMESH' if item.mill_strategy == 'Z_CONTOUR' else 'GRID'
            row.prop(item, "name", text="", emboss=False, icon=strat_icon)
            tp_obj = bpy.data.objects.get(item.toolpath_obj_name)
            if tp_obj:
                vis_icon = 'HIDE_ON' if tp_obj.hide_get() else 'HIDE_OFF'
                op_vis = row.operator("object.bezcam_toggle_op_vis", text="", icon=vis_icon, emboss=False)
                op_vis.op_index = index
            else:
                row.label(text="", icon='BLANK1')


class BEZCAM_PT_MainPanel(Panel):
    bl_label = "Toolpath Generator"
    bl_idname = "BEZCAM_PT_main_panel"
    bl_space_type = 'VIEW_3D'
    bl_region_type = 'UI'
    bl_category = 'Toolpath'

    def draw(self, context):
        layout = self.layout
        obj, props, idx = get_target_mesh_and_op(context)

        if not obj:
            layout.label(text="Select a Mesh object", icon='INFO')
            return

        # Seznam operací (jako modifikátory)
        op_box = layout.box()
        op_box.label(text=f"Operations for '{obj.name}':", icon='MODIFIER')
        row_list = op_box.row()
        row_list.template_list("BEZCAM_UL_Operations", "", obj, "bezcam_ops", obj, "bezcam_op_index", rows=3)
        col_btn = row_list.column(align=True)
        col_btn.operator("object.bezcam_add_op", icon='ADD', text="")
        col_btn.operator("object.bezcam_remove_op", icon='REMOVE', text="")

        row_gen = op_box.row(align=True)
        row_gen.scale_y = 1.4
        row_gen.operator("object.bezcam_generate", icon='CURVE_BEZCURVE')

        if not props:
            op_box.label(text="Click '+' or 'Generate' to create an operation.", icon='HAND')
            return

        tech_box = layout.box()
        tech_box.label(text="Manufacturing Process (3D Print coming soon)", icon='PREFERENCES')
        row = tech_box.row(align=True)
        row.scale_y = 1.3
        row.enabled = False
        row.prop(props, "process_type", expand=True)

        if props.process_type == 'ADDITIVE':
            tech_box.prop(props, "nozzle_diameter")
            tech_box.prop(props, "infill_stepover")
        else:
            tech_box.prop(props, "mill_strategy")
            tech_box.prop(props, "tool_diameter")
            tech_box.prop(props, "stock_to_leave")
            tech_box.prop(props, "mill_stepover")
            if props.mill_strategy == 'Z_CONTOUR':
                tech_box.prop(props, "stock_offset")

        box = layout.box()
        box.label(text="Slicing & Bezier Fitting", icon='MOD_REMESH')
        box.prop(props, "layer_height")
        box.prop(props, "units_in_mm")
        box.prop(props, "handle_ratio")
        box.prop(props, "sharp_angle_deg")
        box.prop(props, "curve_resolution")
        box.prop(props, "preview_radius")

        box2 = layout.box()
        box2.label(text="Kinematics & Home Position", icon='DRIVER_DISTANCE')
        box2.prop(props, "feed_max")
        box2.prop(props, "feed_corner_min")
        box2.prop(props, "accel_max")
        row_h = box2.row(align=True)
        row_h.prop(props, "home_x", text="X")
        row_h.prop(props, "home_y", text="Y")
        row_h.prop(props, "home_z", text="Z")

        mach = context.scene.bezcam_props
        box_safe = layout.box()
        box_safe.label(text="Machine Limits & Spindle Safety", icon='LOCKED')
        row_x = box_safe.row(align=True)
        row_x.prop(mach, "mach_x_min", text="X min")
        row_x.prop(mach, "mach_x_max", text="X max")
        row_y = box_safe.row(align=True)
        row_y.prop(mach, "mach_y_min", text="Y min")
        row_y.prop(mach, "mach_y_max", text="Y max")
        row_z = box_safe.row(align=True)
        row_z.prop(mach, "mach_z_min", text="Z min")
        row_z.prop(mach, "mach_z_max", text="Z max")

        row_mf = box_safe.row(align=True)
        row_mf.prop(mach, "mach_max_feed_xy", text="Max XY")
        row_mf.prop(mach, "mach_max_feed_z", text="Max Z")
        box_safe.prop(mach, "mach_max_rpm")

        row_sp = box_safe.row(align=True)
        row_sp.prop(mach, "tool_stickout", text="Stickout")
        row_sp.prop(mach, "spindle_radius", text="Spindle R")

        row_chk = box_safe.row()
        row_chk.scale_y = 1.4
        row_chk.operator("object.bezcam_check_collisions", icon='CHECKMARK')

        box3 = layout.box()
        box3.label(text=f"G-Code Export ({props.name})", icon='EXPORT')
        box3.prop(props, "gcode_dialect")
        box3.prop(props, "gcode_curve_mode")
        row_s = box3.row(align=True)
        row_s.prop(props, "spindle_rpm")
        row_s.prop(props, "tool_number")
        box3.prop(props, "plunge_feed")
        if props.gcode_curve_mode == 'G1':
            box3.prop(props, "linearize_tol")
        row_exp = box3.row()
        row_exp.scale_y = 1.4
        row_exp.operator("object.bezcam_export_gcode", icon='FILE_TICK')


classes = (
    BEZCAM_PG_Operation,
    BEZCAM_PG_Settings,
    BEZCAM_UL_Operations,
    BEZCAM_OT_AddOperation,
    BEZCAM_OT_RemoveOperation,
    BEZCAM_OT_ToggleOpVisibility,
    BEZCAM_OT_GenerateToolpath,
    BEZCAM_OT_CheckCollisions,
    BEZCAM_OT_ToggleToolpath,
    BEZCAM_OT_ExportGCode,
    BEZCAM_PT_MainPanel,
)


def register():
    for cls in classes:
        bpy.utils.register_class(cls)
    bpy.types.Scene.bezcam_props = PointerProperty(type=BEZCAM_PG_Settings)
    bpy.types.Object.bezcam_ops = CollectionProperty(type=BEZCAM_PG_Operation)
    bpy.types.Object.bezcam_op_index = IntProperty(default=0)


def unregister():
    for cls in reversed(classes):
        bpy.utils.unregister_class(cls)
    del bpy.types.Object.bezcam_ops
    del bpy.types.Object.bezcam_op_index
    del bpy.types.Scene.bezcam_props


if __name__ == "__main__":
    register()
