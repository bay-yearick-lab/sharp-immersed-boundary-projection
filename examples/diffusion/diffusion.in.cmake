! --- Grid
Grid name :		grid
Grid mode :		define
Grid I/O :		HDF5
Grid write :		.true.

! Mesh
Mesh config :		periodic
icyl :			0
Domain bounds : -0.5	-0.5	-0.5
                0.5     0.5	 0.5
Cell count :		32	32	32
Periodicity :		1	1	1
Partitioning :		@NXPROC@        @NYPROC@        @NZPROC@

! ********* Scalar Transport ********* !
BC : Neumann
Simulation Type : advection
Diffusion Coefficient : 0.01
Initial Condition : Plane Wave

! ********* Definitions ********* !

! Shapes (spheres)
!Spheres :		1
!Sphere radius :		0.25
!Sphere center :		0.0	0.0	0.0
!Sphere 1 radius :	0.15
!Sphere 1 center :	0.0	0.0	0.0
!Sphere 2 radius :	0.1
!Sphere 2 center :	0.475	0.475	0.475
!
!! Shapes (cylinders)
!Cylinders :		1
!Cylinder radius :	0.25
!Cylinder center :	0.0	0.0	0.0
!Cylinder axis :		z
!Cylinder 1 radius :	0.1
!Cylinder 1 center :	0.0	0.0	0.0
!Cylinder 1 axis :	x
!Cylinder 2 radius :	0.1
!Cylinder 2 center :	0.0	0.0	0.475
!Cylinder 2 axis :	y

!Slabs :			1
!Slab width :		0.1
!Slab center :		0.0	0.0	0.0
!Slab cardinal :		3	1	2

!Channels :			1
!Channel width :		1.71
!Channel center :	5.0	2.5	0.0
!Channel angle : .0754

Cutcell threshold :		1.0e-1
Refinement level :		1
Reconstruction :		MoF
! ********* Solver stuff ********* !

! --- Timestep
Timestep size :		1.0
CFL number :		1.0
Subiterations :		2

! --- Run
Maximum time :		1.0
Maximum iterations :	10000000
Maximum wall time :	24.0

! --- Multiphase
Time order :		4
Geometric transport :	semi-lagrangian!flux-based
Reconstruction :	MoF!LVIRA

Identify bubbles :	.false.
Identify droplets :	.false.

! --- Velocity
Configuration :		uniform
Streamwise :    0.5
Velocity :		1.0	1.0	1.0

! ********* I/O stuff ********* !

! --- HDF5
1D chunk size :		64
3D chunk size :		16	16	16

! --- Start
!I/O start type :	HDF5
!I/O start prefix :	restart
I/O start file :	restart.h5

! --- Restart
I/O restart type :	HDF5
I/O restart prefix :	diffusion
I/O restart replace :	.false.
I/O restart frequency :	2.4999999999999e-2

! --- PLIC
I/O plic prefix :	@PLICNAME@
I/O plic replace :	.false.
I/O plic frequency :	2.4999999999999e-2
