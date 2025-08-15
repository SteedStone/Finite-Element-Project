# Finite Elements : LEPL1110

## Project Overview

This project is part of the **LEPL1110 - Introduction to Finite Elements** course for the 2024-25 academic year. The objective is to develop and certify a numerical application for **linear elasticity** using finite element methods.

### Project Goals

The project consists of three main objectives:

1. **Problem Definition**: Design an original 2D linear elasticity problem (plane stress/strain or axisymmetric) including:
   - Geometry definition with practical relevance
   - Material parameter selection
   - Boundary conditions specification (displacements and contact forces)
   - Ensuring mathematical well-posedness (no rigid body motion)

2. **Finite Element Code Development**: Create an efficient, well-documented, and robust C program capable of:
   - Solving 2D linear elasticity problems (plane stress/strain and axisymmetric)
   - Working with linear triangular elements (and optionally bilinear quadrilaterals)
   - Computing stress field components at mesh nodes
   - Using efficient solvers (band, frontal, or iterative like conjugate gradients)

3. **Problem Analysis**: Apply the developed code to solve the chosen problem and analyze results through:
   - Original and efficient visualization of results
   - Optional animation creation
   - Optional experimental validation

### Technical Requirements

#### Core Features (Required)
- Linear triangular finite elements
- Plane stress and plane strain models
- Axisymmetric linear elasticity
- Efficient linear solver implementation
- Stress computation at nodes

#### Optional Features (Bonus)
- Bilinear quadrilateral elements
- Normal/tangential boundary conditions
- Frontal linear solver
- Node/element renumbering algorithms
- Result visualization and animation
- Experimental analysis

### Real-World Applications

This finite element solver can analyze various engineering structures including:
- Shelf supports and brackets
- Piping systems and tubing
- Tuning forks and resonators
- Bridge components
- Cathedral vaults and arches
- General metallic structures and components

## Authors

- **Student:** Guerand Dewell
- **Student:** Romain Valadi

## Table of Contents

- [Project Overview](#project-overview)
- [Installation & Setup](#installation--setup)
- [Program Overview](#program-overview)
- [Usage Guide](#usage-guide)
  - [myMesh - Mesh Generation](#mymesh---mesh-generation)
  - [myFem - Problem Solving](#myfem---problem-solving)
  - [myVisualisation - Animation Creation](#myvisualisation---animation-creation)
- [Project Evaluation](#project-evaluation)
- [Screenshots](#screenshots)



## Installation & Setup

To launch the program, follow these steps:

1. **Prerequisites**: Ensure you have Python installed on your system (version 3.8 or higher).

2. **Compilation**: Compile the makefile and create the executables:
   ```bash
   cmake CMakeLists.txt 
   make
   ```

## Program Overview

This finite element analysis program consists of three main executables:

| Executable | Purpose |
|------------|---------|
| `myMesh` | Generate mesh for different geometries |
| `myFem` | Solve the finite element problem |
| `myVisualisation` | Create animations of forces acting on structures |

## Usage Guide

### myMesh - Mesh Generation

**Runtime Options:**
- **Shape type**: `1` = Triangle, `2` = Hexagon
- **Visualize shape**: `1` = Yes, `2` = No
- **Mesh type**: `0` = Triangles, `1` = Quadrilaterals
- **Large problem**: `0` = No, `1` = Yes



> ⚠️ **Important**: After generating the mesh, run `python test.py` to validate the output.

``` bash
./myMesh option1 option2 option3 option4
python test.py ⚠️
```

### myFem - Problem Solving

**Initial Option:**
- Provide file path to the mesh data
By default use this command 
``` bash
./myFem data/mesh_fix.txt data/problem.txt
```

**Interactive Controls During Execution:**

#### Mode Selection
- `V`: Default visualization of mesh with displacement (Geometry mode)
- `S`: Show matrix visualization (Matrix mode)

#### Matrix Mode Controls
- `F`: Display full solver results
- `B`: Display band solver results
- `X`: Apply X-direction renumbering
- `Y`: Apply Y-direction renumbering
- `N`: No renumbering

#### Geometry Mode Controls
- `X`: Display forces in X direction
- `Y`: Display forces in Y direction
- `K`: Display Sigma stress in X direction
- `L`: Display Sigma stress in Y direction
- `T`: Highlight nodes that exceed failure criteria

### myVisualisation - Animation Creation

To generate visualization videos:
```bash
make video
```

## Screenshots

<div style="display: flex; flex-wrap: wrap; gap: 20px; justify-content: center;">

### Mesh Generation Examples
<table>
<tr>
<td align="center">
<img src="Pictures/Mesh.png" alt="Triangle Mesh" width="400"/>
<br><b>Triangle Mesh Generation</b>
</td>
<td align="center">
<img src="Pictures/mesh_quadru.png" alt="Quadrilateral Mesh" width="400"/>
<br><b>Quadrilateral Mesh Generation</b>
</td>
</tr>
<tr>
<td align="center" colspan="2">
<img src="Pictures/mesh_hex_quadru.png" alt="Hexagonal Quadrilateral Mesh" width="400"/>
<br><b>Hexagonal Quadrilateral Mesh</b>
</td>
</tr>
</table>

### Force Analysis Results
<table>
<tr>
<td align="center">
<img src="Pictures/force_in_x.png" alt="X Forces" width="400"/>
<br><b>Forces in X Direction</b>
</td>
<td align="center">
<img src="Pictures/force_in_y.png" alt="Y Forces" width="400"/>
<br><b>Forces in Y Direction</b>
</td>
</tr>
<tr>
<td align="center" colspan="2">
<img src="Pictures/forceacting.png" alt="Force Acting" width="400"/>
<br><b>Forces Acting on Structure</b>
</td>
</tr>
</table>

### Stress Analysis Results
<table>
<tr>
<td align="center">
<img src="Pictures/sigma_x.png" alt="X Stress" width="400"/>
<br><b>Sigma Stress in X Direction</b>
</td>
<td align="center">
<img src="Pictures/sigma_y.png" alt="Y Stress" width="400"/>
<br><b>Sigma Stress in Y Direction</b>
</td>
</tr>
</table>

### Matrix Solver Visualization
<table>
<tr>
<td align="center">
<img src="Pictures/full_without_num.png" alt="Full Solver" width="400"/>
<br><b>Full Solver Matrix (No Renumbering)</b>
</td>
<td align="center">
<img src="Pictures/band_without_num.png" alt="Band Solver" width="400"/>
<br><b>Band Solver Matrix (No Renumbering)</b>
</td>
</tr>
<tr>
<td align="center">
<img src="Pictures/band_x_num.png" alt="Band X Renumbering" width="400"/>
<br><b>Band Solver with X Renumbering</b>
</td>
<td align="center">
<img src="Pictures/band_y_num.png" alt="Band Y Renumbering" width="400"/>
<br><b>Band Solver with Y Renumbering</b>
</td>
</tr>
</table>

</div>