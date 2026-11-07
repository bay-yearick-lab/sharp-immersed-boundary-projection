[x]
Cell count : 32
DM Boundary : PERIODIC
Minimum abscissa : 0.0
Maximum abscissa : 1.0

[y]
Cell count : 32
DM Boundary : PERIODIC
Minimum abscissa : 0.0
Maximum abscissa : 1.0

[z]
Cell count : 32
DM Boundary : PERIODIC
Minimum abscissa : 0.0
Maximum abscissa : 1.000000E+00

[Time]
Initial iteration : 0
Maximum iterations : 600
Subiterations : 2
Initial time : 0.0
Maximum time : 3.0
Maximum wall time : 1.0
Initial timestep : 5.0000E-03
Previous timestep : 5.0000E-03
Maximum timestep size : 1.0
CFL number : 1.0

[Mesh]
Grid mode : read
Grid I/O : HDF5
Grid write : .true.
Periodicity : 1 1 1

[IO]
# HDF5
1D chunk size : 64
3D chunk size : 16 16 16

# Start
# I/O start type :        HDF5
# I/O start prefix :      restart
I/O start file : restart.h5

# Restart
I/O restart type : HDF5
I/O restart prefix : data
I/O restart replace : .false.
I/O restart frequency : 2.4999999999999e-2
I/O reference file : restart.h5

[Flow]
Configuration : uniform
# Velocity :              1.0 1.0 1.0
# Rotation center :       0.5 0.5 0.5

[Velocity]
Prototype: uniform
Velocity :              1.0 1.0 1.0
Time: 0.0
;Period: 3.0
Variable name : velocity

[Multiphase]
Variable name : multiphase
Time order : 4
Geometric transport : flux
;semi-lagrangian
Reconstruction : lvira
;MoF

Plic load balance : .true.
Geosport load balance : .true.

Identify bubbles : .true.
Identify droplets : .true.

# PLIC
I/O plic prefix : kinematics
I/O plic replace : .false.
I/O plic frequency : 2.4999999999999e-2

Boundary condition (x-) : 3D deformation
Boundary condition (x+) : 3D deformation
; vim: set ts=3 sw=3 sts=3 filetype=ini:
