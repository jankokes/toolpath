# Toolpath Generator for Blender

**Toolpath Generator** is a native, lightweight CAM add-on for Blender (4.2+) that slices 3D mesh geometry directly into **analytical cubic Bézier toolpaths**. Instead of approximating curves with thousands of tiny, jerky linear segments—or relying on heavy external libraries—it reconstructs true geometric splines in milliseconds with sharp-edge preservation, physics-based corner feedrate planning, and fast 2D collision checking.



https://github.com/user-attachments/assets/38001ea0-6d81-4d47-a8ed-3f9eb10614f4



## Project Status & Roadmap

- [x] **Analytical Mesh-to-Bézier Conversion** (`Z-Contour / Spiral` 2.5D slicing)
- [x] **Automatic Sharp-Edge Preservation** (from `sharp_edge` attribute & dihedral angle threshold)
- [x] **Rolling-Ball Tool Compensation** (`Tool Diameter` + `Stock to Leave` allowance)
- [x] **3D Raster Profiling** (`X-Raster` & `Y-Raster` with vertical side-wall drops)
- [x] **Physics-Based Feedrate Planning** (corner deceleration, look-ahead acceleration & viewport heatmap)
- [x] **Modular Modifier-Style Operations** (per-object operation stack with independent visibility & export)
- [x] **Multi-Dialect G-Code Export** (`GRBL`, `LinuxCNC`, `Fanuc` in `G1` & native `G5` spline modes)
- [x] **Machine Limits & Fast 2D Spindle Collision Check** (work envelope soft limits, rapid gouge & collet/spindle clearance check)

---

## Key Features

### 1. Analytical Mesh-to-Bézier Conversion
* **True Cubic Splines:** Slices 3D meshes along horizontal (`Z`) or vertical (`XZ` / `YZ`) planes and fits smooth cubic Bézier handles (`M1`, `M2`) directly onto the resulting contours.
* **Automatic Sharp-Edge Preservation:** Detects sharp creases either from Blender's `sharp_edge` attribute or automatically via a configurable dihedral angle threshold (`Auto Sharp Angle`). Sharp corners keep crisp, zero-radius vertices so the tool never rounds off critical mechanical edges.
* **Rolling-Ball Tool Compensation:** Offsets toolpaths by the exact tool radius (`Tool Diameter / 2`) plus optional `Stock to Leave` allowance, rounding convex outer corners for high-speed continuous motion while keeping inner pocket corners sharp.

### 2. Multi-Strategy Machining
* **Z-Contour / Spiral (2.5D):** Automatically detects horizontal pocket floors, step-downs, and inner islands. Generates continuous spiral passes inside pockets and outward spiral roughing passes around outer contours.
* **X-Raster & Y-Raster (3D Profiling):** Slices the model with parallel vertical planes along the X or Y axis, applying profile offset compensation, sharp-edge detection in `XZ`/`YZ`, and full perimeter side-wall drops down to the base plane.

### 3. Physics-Based Feedrate Planning & Visualization
* **Corner Deceleration & Look-Ahead:** Computes entry and exit velocities (`feed_from`, `feed_to`) for every Bézier segment using centripetal acceleration limits ($v = \sqrt{a_{\max} \cdot R}$) and linear acceleration/braking ramps ($v^2 = v_0^2 + 2as$).
* **Zone-Aware Speeds:** Automatically distinguishes between rapid safe-Z travels (`RAPID`), finish passes along part walls (`WALL`), and roughing passes (`ROUGH`).
* **Real-Time Viewport Heatmap:** Uses Geometry Nodes and a custom shader to color-code the generated 3D curve by feedrate—from **blue** (sharp corner deceleration) through **cyan/green** (cutting) to **red** (rapid travel).

### 4. Machine Limits & Fast 2D Spindle Collision Check
* **Machine Work Envelope & Kinematics:** Configure global machine soft limits (`X/Y/Z min/max`), maximum XY/Z feedrates, and maximum spindle RPM.
* **Instant 2D Slice Clearance Verification:** Instead of slow 3D mesh-to-mesh boolean checks, the **Check Collisions & Limits** operator slices the workpiece at `Z + Tool Stickout` (with per-layer caching) and checks the full spindle/collet radius (`Spindle R`) against part walls and islands in milliseconds.
* **Visual Collision Markers:** Automatically highlights any soft-limit violations, rapid gouges, or spindle/holder collisions with red 3D markers directly in the viewport.

### 5. Modular Modifier-Style Operations
* **Per-Object Operation Stack:** Add, rename, hide/show, or delete multiple independent operations on any mesh object (e.g., roughing with `0.5 mm` stock-to-leave followed by `X-Raster` and `Y-Raster` finishing passes).
* **Independent G-Code Export:** Each operation generates its own native Blender `CURVE` object and exports to an individual CNC file, allowing different tools, speeds, or machines per operation.

### 6. Multi-Dialect G-Code Export (`G1` & `G5`)
* **Supported Postprocessors:**
  * **GRBL / FluidNC** (`G21 G90 G17`, `M3 S...`)
  * **LinuxCNC / Mach3** (`G64` path blending, tool length offsets `G43`)
  * **Fanuc / Haas ISO** (Block numbering `N10...`, `M06`, `G43 H...`, `G28` safe retract)
* **Output Modes:**
  * **`G1` (Adaptive Linearization + Feed Interpolation):** Subdivides Bézier curves within a user-defined tolerance (`Linearize Tol`) and interpolates `F` feedrates across micro-segments for smooth motion on any controller.
  * **`G5` (Native Cubic Splines):** Outputs native `G5 I J P Q X Y` Bézier spline commands directly for controllers that support hardware spline interpolation (e.g., LinuxCNC).

---

## Installation

1. Download the latest release `.zip` from this repository.
2. In Blender, go to **Edit > Preferences > Get Extensions / Add-ons > Install from Disk** and select the `.zip` file.
3. Enable **Toolpath Generator** in the Add-ons list.
4. Open the 3D Viewport sidebar (`N`) and navigate to the **Toolpath** tab.

---

## Quick Start Workflow

1. **Select a Mesh:** Click any 3D mesh object in your scene (ensure `Scene Scale is 1 BU = 1 mm` matches your modeling units).
2. **Add an Operation:** Click **`+`** in the *Operations* list (or click **Generate Active Operation** directly).
3. **Configure Strategy & Tool:** Choose `Z-Contour / Spiral`, `X-Raster`, or `Y-Raster`, set your `Tool Diameter`, `Stock to Leave`, and `Layer / Stepdown`.
4. **Verify Safety:** Set your machine envelope, `Stickout`, and `Spindle R`, then click **Check Collisions & Limits** to verify there are no spindle collisions or out-of-bounds moves.
5. **Export G-Code:** Select your target `Postprocessor` and `Curve Output` (`G1` or `G5`), set `Spindle RPM` and `Plunge Feed`, and click **Export G-Code**.

---

## License

This project is licensed under the **GNU General Public License v3.0 or later (GPL-3.0-or-later)**.
