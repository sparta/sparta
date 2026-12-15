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
  CPU time = 0.000622703 secs
  create/ghost percent = 92.4531 7.54694
balance_grid        rcb cell
Balance grid migrated 0 cells
  CPU time = 0.000108596 secs
  reassign/sort/migrate/ghost percent = 70.8829 0.385834 15.1424 13.5889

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
     100  0.028488357    21219      517      347        0       18 
     200   0.11703394    30157      816      486        0      254 
     300   0.21757844    30206      837      505        0      218 
     400   0.31951793    30074      834      500        0      246 
     500   0.42095163    30344      860      509        0      192 
Loop time of 0.421036 on 1 procs for 500 steps with 30344 particles
Performance: 1187.546 timesteps/s, 36.035 Mparticle-step/s

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Move    | 0.17341    | 0.17341    | 0.17341    |   0.0 | 41.19
Coll    | 0.083346   | 0.083346   | 0.083346   |   0.0 | 19.80
Sort    | 0.027332   | 0.027332   | 0.027332   |   0.0 |  6.49
Comm    | 0.057899   | 0.057899   | 0.057899   |   0.0 | 13.75
Modify  | 0.078055   | 0.078055   | 0.078055   |   0.0 | 18.54
Output  | 0.00050443 | 0.00050443 | 0.00050443 |   0.0 |  0.12
MPI Sync| 0.00040419 | 0.00040419 | 0.00040419 |   0.0 |  0.10
Other   |            | 8.561e-05  |            |       |  0.02

Particle moves    = 13038800 (13M)
Cells touched (std move) = 0 (0K)
Particle comms    = 0 (0K)
Boundary collides = 0 (0K)
Boundary exits    = 78156 (78.2K)
SurfColl checks   = 0 (0K)
SurfColl occurs   = 0 (0K)
Surf reactions    = 0 (0K)
Collide attempts  = 351036 (0.351M)
Collide occurs    = 212594 (0.213M)
Reactions         = 0 (0K)
Particles stuck   = 0
Axisymm bad moves = 0

Particle-moves/CPUsec/proc: 3.09683e+07
Particle-moves/step: 26077.6
Cell-touches/particle/step (std move): 0
Particle comm iterations/step: 1
Particle fraction communicated: 0
Particle fraction colliding with boundary: 0
Particle fraction exiting boundary: 0.00599411
Surface-checks/particle/step: 0
Surface-collisions/particle/step: 0
Surf-reactions/particle/step: 0
Collision-attempts/particle/step: 0.0269224
Collisions/particle/step: 0.0163047
Reactions/particle/step: 0

Particles: 30344 ave 30344 max 30344 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Cells:      200 ave 200 max 200 min
Histogram: 1 0 0 0 0 0 0 0 0 0
GhostCell: 0 ave 0 max 0 min
Histogram: 1 0 0 0 0 0 0 0 0 0
EmptyCell: 0 ave 0 max 0 min
Histogram: 1 0 0 0 0 0 0 0 0 0
