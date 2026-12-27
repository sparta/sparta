SPARTA (27 Aug 2026)
Running on 4 MPI task(s)
################################################################################
# 2d axisymmetric flow through a duct
#
# Exercises the optimized move on an axisymmetric model.  The fast path folds
# the end-of-step position back into the axisymmetric plane once for the whole
# timestep, where the normal move does it at every cell crossing; both give the
# same point, since each remap is a rotation applied to the position and the
# velocity together and the radial coordinate is unchanged by it.
#
# The axis itself needs no boundary condition, and an outflow face at the
# outer radius is handled on the fast path.  A reflecting outer radial face
# would not be, since that face is a cylinder -- see the global doc page.
#
# Run the same script with "-var opt no" to compare against the normal move.
# The optimized move performs one remap per timestep where the normal move
# performs one per cell crossing, so the two are identical while a particle
# stays within a cell over a timestep, as it does at the timestep used here,
# and differ in the last few digits once particles cross cells.
#
# Note:
#  - The "comm/sort" option to the "global" command is used to match MPI runs.
#  - The "twopass" option is used to match Kokkos runs.
################################################################################

variable            opt index yes

seed	    	    12345
dimension   	    2
global              gridcut 0.0 comm/sort yes optmove ${opt}
global              gridcut 0.0 comm/sort yes optmove yes

boundary	    o ao p

create_box          -0.25 0.25 0.0 0.25 -0.5 0.5
Created orthogonal box = (-0.25 0 -0.5) to (0.25 0.25 0.5)
create_grid 	    20 10 1
WARNING: Could not acquire nearby ghost cells b/c grid partition is not clumped (/home/teichmann/sparta/src/grid.cpp:498)
Created 200 child grid cells
  CPU time = 0.000863606 secs
  create/ghost percent = 91.3567 8.64329
balance_grid        rcb cell
Balance grid migrated 120 cells
  CPU time = 0.000516123 secs
  reassign/sort/migrate/ghost percent = 59.7026 0.330154 23.7689 16.1983

global		    nrho 1.e20 fnum 1.e17 weight cell radius

species		    air.species N2
mixture		    air N2 vstream 3472.0 0.0 0.0 temp 300.0

fix                 in emit/face air xlo twopass
collide		    vss air air.vss

fix                 gcheck grid/check 1 error

stats		    100
stats_style	    step cpu np nattempt ncoll nbound nexit

timestep 	    1.e-6
run 		    500
Memory usage per proc in Mbytes:
  particles (ave,min,max) = 0 0 0
  grid      (ave,min,max) = 1.51379 1.51379 1.51379
  surf      (ave,min,max) = 0 0 0
  modify    (ave,min,max) = 0 0 0
  total     (ave,min,max) = 1.51379 1.51379 1.51379
Step CPU Np Natt Ncoll Nbound Nexit 
       0            0        0        0        0        0        0 
     100  0.021552841    21198      519      328        0       12 
     200  0.045656009    30415      824      518        0      201 
     300  0.078922143    30230      842      515        0      222 
     400   0.11177187    30526      860      512        0      234 
     500   0.14364711    30403      862      506        0      209 
Loop time of 0.143747 on 4 procs for 500 steps with 30403 particles
Performance: 3478.343 timesteps/s, 105.752 Mparticle-step/s

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Move    | 0.03097    | 0.049101   | 0.061369   |   5.2 | 34.16
Coll    | 0.010042   | 0.015039   | 0.019237   |   2.8 | 10.46
Sort    | 0.0032017  | 0.0047721  | 0.0057645  |   1.5 |  3.32
Comm    | 0.016519   | 0.019457   | 0.02356    |   2.0 | 13.54
Modify  | 0.01027    | 0.019597   | 0.027686   |   4.4 | 13.63
Output  | 9.6707e-05 | 0.0002437  | 0.0004396  |   0.0 |  0.17
MPI Sync| 0.016183   | 0.035507   | 0.072381   |  11.7 | 24.70
Other   |            | 2.998e-05  |            |       |  0.02

Particle moves    = 13085758 (13.1M)
Cells touched (std move) = 0 (0K)
Particle comms    = 270909 (0.271M)
Boundary collides = 0 (0K)
Boundary exits    = 78661 (78.7K)
SurfColl checks   = 0 (0K)
SurfColl occurs   = 0 (0K)
Surf reactions    = 0 (0K)
Collide attempts  = 353177 (0.353M)
Collide occurs    = 215030 (0.215M)
Reactions         = 0 (0K)
Particles stuck   = 0
Axisymm bad moves = 0

Particle-moves/CPUsec/proc: 2.27584e+07
Particle-moves/step: 26171.5
Cell-touches/particle/step (std move): 0
Particle comm iterations/step: 1
Particle fraction communicated: 0.0207026
Particle fraction colliding with boundary: 0
Particle fraction exiting boundary: 0.00601119
Surface-checks/particle/step: 0
Surface-collisions/particle/step: 0
Surf-reactions/particle/step: 0
Collision-attempts/particle/step: 0.0269894
Collisions/particle/step: 0.0164324
Reactions/particle/step: 0

Particles: 7600.75 ave 7775 max 7371 min
Histogram: 1 0 0 1 0 0 0 0 0 2
Cells:      50 ave 50 max 50 min
Histogram: 4 0 0 0 0 0 0 0 0 0
GhostCell: 15 ave 20 max 10 min
Histogram: 2 0 0 0 0 0 0 0 0 2
EmptyCell: 15 ave 20 max 10 min
Histogram: 2 0 0 0 0 0 0 0 0 2
