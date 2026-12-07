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

The mid-edge nodes on the wall lie off the straight edges, on the curved vessel
surface (by a median of 7% and up to 23% of the edge length). The mesh also lies
far from the origin: its centroid is about 40 mean edge lengths away from it.
The case covers two computations on the curved wall faces.

- `set_bc::set_bc_dir_wl` evaluates the velocity and pressure shape functions
  of the parent element at the Gauss points of each wall face element. It used
  to find those points by inverting the map of the parent element with Newton's
  method, whose stopping tolerance is relative to the coordinates. On this mesh
  the inversion failed at 12 of the 1981 Gauss points of the wall (at 11 the
  shape functions at its result fell outside their bounds, at 1 it did not
  converge), and the solver aborted during the first assembly with "Error in
  computing shape functions". The points are now computed from the reference
  coordinates of the face nodes, which is exact.
- `nn::gnnb` orients the normal of a face element by comparing it with the
  vector from a node of the parent element off the face to a node on the face.
  On a curved face the normal turns, and at 46 of the 1981 Gauss points of the
  wall it pointed into the element. The weak condition then let the wall slide
  at up to 90% of the largest velocity of the corrected flow. The normal is now
  oriented by the normal of the flat triangle through the face corners, and the
  wall slides at less than 10% of the largest velocity.
