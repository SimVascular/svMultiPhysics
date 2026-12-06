# **Problem Description**

Flow through a branching pulmonary artery discretized with quadratic
tetrahedra (TET10), with the no-slip condition on the wall applied weakly.
The case is `quadratic_tet10` with the wall condition changed, and it reads
the mesh of that case.

```
<Add_BC name="wall" >
   <Type> Dir </Type>
   <Time_dependence> Steady </Time_dependence>
   <Weakly_applied> true </Weakly_applied>
   <Penalty_parameter> 1000.0 </Penalty_parameter>
   <Value> 0.0 </Value>
</Add_BC>
```

The mid-edge nodes on the wall lie on the curved vessel surface, and the mesh
lies far from the origin compared to the size of its elements, as image-based
meshes do. The case covers two computations on the curved wall faces:

- `set_bc::set_bc_dir_wl` evaluates the velocity and pressure shape functions
  of the parent element at the Gauss points of each wall face element. It used
  to locate those points by inverse-mapping their physical coordinates with
  Newton's method, whose tolerance is relative to the coordinates. On this mesh
  the iteration stops just outside the face at 12 of the 1981 Gauss points of
  the wall, and the shape function bounds check that followed aborted the run
  before the first iteration. The points are now computed from the reference
  coordinates of the face nodes, which is exact.
- `nn::gnnb` orients the normal of a face by comparing it with the vector from
  an interior node of the parent element to the face. On a curved face the
  normal turns, and at 46 of the 1981 Gauss points of the wall it turned far
  enough to be oriented into the vessel. The weak condition then let the wall
  slide at up to 90% of the largest velocity. The normal is now oriented by
  the normal of the straight face through the face corners, and the wall
  slides at less than 10% of the largest velocity.
