SPARTA (27 Aug 2026)
Running on 1 MPI task(s)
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
Created 200 child grid cells
  CPU time = 0.00126493 secs
  create/ghost percent = 95.5468 4.45323
balance_grid        rcb cell
Balance grid migrated 0 cells
  CPU time = 0.000133396 secs
  reassign/sort/migrate/ghost percent = 69.1497 0.405559 13.367 17.0777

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
     100  0.033037097    21294      529      341        0        8 
     200   0.11572115    30326      836      522        0      223 
     300   0.21930895    30116      834      512        0      207 
     400   0.34332592    30328      861      492        0      243 
     500   0.44316234    30332      863      501        0      201 
Loop time of 0.443202 on 1 procs for 500 steps with 30332 particles
Performance: 1128.155 timesteps/s, 34.219 Mparticle-step/s

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Move    | 0.2062     | 0.2062     | 0.2062     |   0.0 | 46.52
Coll    | 0.067888   | 0.067888   | 0.067888   |   0.0 | 15.32
Sort    | 0.028829   | 0.028829   | 0.028829   |   0.0 |  6.50
Comm    | 0.059795   | 0.059795   | 0.059795   |   0.0 | 13.49
Modify  | 0.079717   | 0.079717   | 0.079717   |   0.0 | 17.99
Output  | 0.00029048 | 0.00029048 | 0.00029048 |   0.0 |  0.07
MPI Sync| 0.00040841 | 0.00040841 | 0.00040841 |   0.0 |  0.09
Other   |            | 7.712e-05  |            |       |  0.02

Particle moves    = 13074737 (13.1M)
Cells touched (std move) = 0 (0K)
Particle comms    = 0 (0K)
Boundary collides = 0 (0K)
Boundary exits    = 78647 (78.6K)
SurfColl checks   = 0 (0K)
SurfColl occurs   = 0 (0K)
Surf reactions    = 0 (0K)
Collide attempts  = 354488 (0.354M)
Collide occurs    = 213530 (0.214M)
Reactions         = 0 (0K)
Particles stuck   = 0
Axisymm bad moves = 0

Particle-moves/CPUsec/proc: 2.95007e+07
Particle-moves/step: 26149.5
Cell-touches/particle/step (std move): 0
Particle comm iterations/step: 1
Particle fraction communicated: 0
Particle fraction colliding with boundary: 0
Particle fraction exiting boundary: 0.00601519
Surface-checks/particle/step: 0
Surface-collisions/particle/step: 0
Surf-reactions/particle/step: 0
Collision-attempts/particle/step: 0.0271124
Collisions/particle/step: 0.0163315
Reactions/particle/step: 0

Particles: 30332 ave 30332 max 30332 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Cells:      200 ave 200 max 200 min
Histogram: 1 0 0 0 0 0 0 0 0 0
GhostCell: 0 ave 0 max 0 min
Histogram: 1 0 0 0 0 0 0 0 0 0
EmptyCell: 0 ave 0 max 0 min
Histogram: 1 0 0 0 0 0 0 0 0 0
