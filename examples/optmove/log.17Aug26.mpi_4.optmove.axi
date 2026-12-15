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
WARNING: Could not acquire nearby ghost cells b/c grid partition is not clumped (/home/user/sparta/src/grid.cpp:498)
Created 200 child grid cells
  CPU time = 0.0119996 secs
  create/ghost percent = 38.0987 61.9013
balance_grid        rcb cell
Balance grid migrated 120 cells
  CPU time = 0.000343776 secs
  reassign/sort/migrate/ghost percent = 66.2708 0.683585 16.8601 16.1855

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
     100  0.020251709    21239      524      344        0       10 
     200  0.041948908    30129      818      501        0      231 
     300  0.063576446    30380      847      475        0      214 
     400  0.085462895    30227      854      519        0      229 
     500   0.10713533    30190      857      514        0      223 
Loop time of 0.107221 on 4 procs for 500 steps with 30190 particles
Performance: 4663.256 timesteps/s, 140.784 Mparticle-step/s

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Move    | 0.026611   | 0.033166   | 0.03937    |   2.6 | 30.93
Coll    | 0.012639   | 0.015265   | 0.017871   |   1.6 | 14.24
Sort    | 0.0023344  | 0.0027893  | 0.003227   |   0.6 |  2.60
Comm    | 0.016503   | 0.018333   | 0.019598   |   0.9 | 17.10
Modify  | 0.0092348  | 0.014277   | 0.02594    |   5.7 | 13.32
Output  | 0.00021212 | 0.00025697 | 0.00031832 |   0.0 |  0.24
MPI Sync| 0.0014716  | 0.023106   | 0.039543   |   9.1 | 21.55
Other   |            | 2.738e-05  |            |       |  0.03

Particle moves    = 13043604 (13M)
Cells touched (std move) = 0 (0K)
Particle comms    = 269968 (0.27M)
Boundary collides = 0 (0K)
Boundary exits    = 78236 (78.2K)
SurfColl checks   = 0 (0K)
SurfColl occurs   = 0 (0K)
Surf reactions    = 0 (0K)
Collide attempts  = 353163 (0.353M)
Collide occurs    = 213280 (0.213M)
Reactions         = 0 (0K)
Particles stuck   = 0
Axisymm bad moves = 0

Particle-moves/CPUsec/proc: 3.04128e+07
Particle-moves/step: 26087.2
Cell-touches/particle/step (std move): 0
Particle comm iterations/step: 1
Particle fraction communicated: 0.0206973
Particle fraction colliding with boundary: 0
Particle fraction exiting boundary: 0.00599804
Surface-checks/particle/step: 0
Surface-collisions/particle/step: 0
Surf-reactions/particle/step: 0
Collision-attempts/particle/step: 0.0270756
Collisions/particle/step: 0.0163513
Reactions/particle/step: 0

Particles: 7547.5 ave 7793 max 7246 min
Histogram: 1 0 0 1 0 0 0 0 1 1
Cells:      50 ave 50 max 50 min
Histogram: 4 0 0 0 0 0 0 0 0 0
GhostCell: 15 ave 20 max 10 min
Histogram: 2 0 0 0 0 0 0 0 0 2
EmptyCell: 15 ave 20 max 10 min
Histogram: 2 0 0 0 0 0 0 0 0 2
