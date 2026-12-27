SPARTA (27 Aug 2026)
Running on 4 MPI task(s)
################################################################################
# beam of particles striking the surface at an inclined angle - free molecular flow (no collisions)
#
# Note:
#  - The "comm/sort" option to the "global" command is used to match MPI runs.
#  - The "twopass" option is used to match Kokkos runs.
# The "comm/sort" and "twopass" options should not be used for production runs.
################################################################################

seed	    	    123456
dimension   	    3
global              gridcut 0.0 comm/sort yes

boundary	    oo oo so

create_box          -11 11 -11 11 0 10
Created orthogonal box = (-11 -11 0) to (11 11 10)
create_grid 	    1 1 1
WARNING: Could not acquire nearby ghost cells b/c grid partition is not clumped (/home/teichmann/sparta/src/grid.cpp:498)
Created 1 child grid cells
  CPU time = 0.000955281 secs
  create/ghost percent = 87.6089 12.3911
balance_grid        rcb cell
Balance grid migrated 0 cells
  CPU time = 0.000548641 secs
  reassign/sort/migrate/ghost percent = 84.2115 1.99621 6.13334 7.65892

global		    nrho 1e10 fnum 1e6

species		    air.species N O
mixture		    air N O vstream 0 1000 -1000

mixture             air N frac 0.8
mixture             air O frac 0.2

surf_collide	    1 td 1000.0 #barrier 1000
#surf_collide	    1 td 500.0 bond 500 0 0
#surf_collide	    1 td 300.0 initenergy 0.01 0 0
#surf_collide	    1 td 1000.0 barrier 1000 bond 500 0 0 initenergy 0.01 0 0

bound_modify        zlo collide 1

region              circle cylinder z 0 -10 1 INF INF
fix                 in emit/face/file air zhi data.beam beam_area nevery 100 region circle twopass

#dump                2 image all 10 image.*.ppm type type pdiam 0.2 surf proc 0.01 size 512 512 zoom 1.75 gline no 0.005
#dump_modify	    2 pad 4

timestep            0.0001

stats		    100
stats_style	    step cpu np nattempt ncoll nscoll nscheck
run 		    1000
Memory usage per proc in Mbytes:
  particles (ave,min,max) = 0 0 0
  grid      (ave,min,max) = 0.435669 0.0762939 1.51379
  surf      (ave,min,max) = 0 0 0
  modify    (ave,min,max) = 0 0 0
  total     (ave,min,max) = 0.435669 0.0762939 1.51379
Step CPU Np Natt Ncoll Nscoll Nscheck 
       0            0        0        0        0        0        0 
     100  0.001634586     3138        0        0        0        0 
     200  0.004785294     6295        0        0        0        0 
     300  0.010656899     7605        0        0        0        0 
     400  0.020904769     7798        0        0        0        0 
     500  0.030821397     7800        0        0        0        0 
     600  0.039320948     7817        0        0        0        0 
     700  0.049660418     7772        0        0        0        0 
     800  0.059184049     7807        0        0        0        0 
     900  0.068689299     7821        0        0        0        0 
    1000  0.078294715     7879        0        0        0        0 
Loop time of 0.0783853 on 4 procs for 1000 steps with 7879 particles
Performance: 12757.494 timesteps/s, 100.516 Mparticle-step/s

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Move    | 0.00017647 | 0.016563   | 0.06566    |  22.0 | 21.13
Coll    | 0          | 0          | 0          |   0.0 |  0.00
Sort    | 0          | 0          | 0          |   0.0 |  0.00
Comm    | 0.00022013 | 0.0004022  | 0.00070047 |   0.0 |  0.51
Modify  | 0.00015961 | 0.0021538  | 0.0079453  |   7.2 |  2.75
Output  | 0.0002358  | 0.00042231 | 0.00087361 |   0.0 |  0.54
MPI Sync| 0.0030977  | 0.058736   | 0.07743    |  13.3 | 74.93
Other   |            | 0.0001078  |            |       |  0.14

Particle moves    = 5440139 (5.44M)
Cells touched     = 5440139 (5.44M)
Particle comms    = 0 (0K)
Boundary collides = 28261 (28.3K)
Boundary exits    = 23587 (23.6K)
SurfColl checks   = 0 (0K)
SurfColl occurs   = 0 (0K)
Surf reactions    = 0 (0K)
Collide attempts  = 0 (0K)
Collide occurs    = 0 (0K)
Reactions         = 0 (0K)
Particles stuck   = 0
Axisymm bad moves = 0

Particle-moves/CPUsec/proc: 1.73506e+07
Particle-moves/step: 5440.14
Cell-touches/particle/step: 1
Particle comm iterations/step: 1
Particle fraction communicated: 0
Particle fraction colliding with boundary: 0.0051949
Particle fraction exiting boundary: 0.00433573
Surface-checks/particle/step: 0
Surface-collisions/particle/step: 0
Surf-reactions/particle/step: 0
Collision-attempts/particle/step: 0
Collisions/particle/step: 0
Reactions/particle/step: 0

Particles: 1969.75 ave 7879 max 0 min
Histogram: 3 0 0 0 0 0 0 0 0 1
Cells:      0.25 ave 1 max 0 min
Histogram: 3 0 0 0 0 0 0 0 0 1
GhostCell: 0 ave 0 max 0 min
Histogram: 4 0 0 0 0 0 0 0 0 0
EmptyCell: 0 ave 0 max 0 min
Histogram: 4 0 0 0 0 0 0 0 0 0

