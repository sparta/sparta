SPARTA (27 Aug 2026)
Running on 1 MPI task(s)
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
Created 1 child grid cells
  CPU time = 0.000741144 secs
  create/ghost percent = 97.1795 2.8205
balance_grid        rcb cell
Balance grid migrated 0 cells
  CPU time = 0.000106366 secs
  reassign/sort/migrate/ghost percent = 76.1766 0.347856 16.4103 7.06523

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
  grid      (ave,min,max) = 1.51379 1.51379 1.51379
  surf      (ave,min,max) = 0 0 0
  modify    (ave,min,max) = 0 0 0
  total     (ave,min,max) = 1.51379 1.51379 1.51379
Step CPU Np Natt Ncoll Nscoll Nscheck 
       0            0        0        0        0        0        0 
     100  0.001102123     3138        0        0        0        0 
     200  0.003579287     6295        0        0        0        0 
     300  0.007662662     7605        0        0        0        0 
     400  0.012048916     7798        0        0        0        0 
     500   0.01631735     7800        0        0        0        0 
     600  0.020323753     7817        0        0        0        0 
     700   0.02412088     7772        0        0        0        0 
     800  0.028244611     7807        0        0        0        0 
     900  0.032534306     7821        0        0        0        0 
    1000  0.037249683     7879        0        0        0        0 
Loop time of 0.0373077 on 1 procs for 1000 steps with 7879 particles
Performance: 26804.130 timesteps/s, 211.190 Mparticle-step/s

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Move    | 0.031779   | 0.031779   | 0.031779   |   0.0 | 85.18
Coll    | 0          | 0          | 0          |   0.0 |  0.00
Sort    | 0          | 0          | 0          |   0.0 |  0.00
Comm    | 0.00024813 | 0.00024813 | 0.00024813 |   0.0 |  0.67
Modify  | 0.0048398  | 0.0048398  | 0.0048398  |   0.0 | 12.97
Output  | 0.00028123 | 0.00028123 | 0.00028123 |   0.0 |  0.75
MPI Sync| 0.00010812 | 0.00010812 | 0.00010812 |   0.0 |  0.29
Other   |            | 5.097e-05  |            |       |  0.14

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

Particle-moves/CPUsec/proc: 1.45818e+08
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

Particles: 7879 ave 7879 max 7879 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Cells:      1 ave 1 max 1 min
Histogram: 1 0 0 0 0 0 0 0 0 0
GhostCell: 0 ave 0 max 0 min
Histogram: 1 0 0 0 0 0 0 0 0 0
EmptyCell: 0 ave 0 max 0 min
Histogram: 1 0 0 0 0 0 0 0 0 0

