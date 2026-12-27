SPARTA (27 Aug 2026)
Running on 1 MPI task(s)
################################################################################
# 2d axisymmetric flow around a circle with specular reflections
#
# Note:
#  - The "comm/sort" option to the "global" command is used to match MPI runs.
#  - The "twopass" option is used to match Kokkos runs.
# The "comm/sort" and "twopass" options should not be used for production runs.
################################################################################

seed	    	    12345
dimension   	    2
global              gridcut 0.0 comm/sort yes

boundary	    o ar p

create_box          -0.25 0.25 0.0 0.25 -0.5 0.5
Created orthogonal box = (-0.25 0 -0.5) to (0.25 0.25 0.5)

create_grid 	    20 10 1
Created 200 child grid cells
  CPU time = 0.000882865 secs
  create/ghost percent = 92.0294 7.97064
balance_grid        rcb cell
Balance grid migrated 0 cells
  CPU time = 0.000125623 secs
  reassign/sort/migrate/ghost percent = 68.3704 0.612149 14.8365 16.181

global		    nrho 1.e20 fnum 1.e17 weight cell radius

species		    air.species N2
mixture		    air N2 vstream 3472.0 0.0 0.0 temp 300.0

fix                 in emit/face air xlo twopass
collide		    vss air air.vss

read_surf           data.circle origin 5 5 0                     trans -5 -5 0 scale 0.05 0.05 1 clip
  50 lines
  clipped to 25 lines
  -0.15 0.15 xlo xhi
  0 0.149704 ylo yhi
  0 0 zlo zhi
  0.0188372 min line length
  24 0 = cells overlapping surfs, overlap cells with unmarked corner pts
  132 44 24 = cells outside/inside/overlapping surfs
  24 = surf cells with 1,2,etc splits
  0.0840933 0.0840933 = cell-wise and global flow volume
  CPU time = 0.000474399 secs
  read/check/sort/surf2grid/ghost/inout/particle percent = 14.7051 24.8213 0.77888 54.3812 5.31346 5.03753 0.0423694
  surf2grid time = 0.000257984 secs
  map/comm1/comm2/comm3/comm4/split percent = 34.7142 6.08836 8.75481 4.41423 25.6725 17.1933

surf_collide	    1 specular
surf_modify         all collide 1

timestep 	    1e-6

#dump                2 image all 50 image.*.ppm type type pdiam 0.002 #	            size 512 512 particle yes #                    gline yes 0.01 #                    surf proc 0.02 zoom 3.5
#dump_modify	    2 pad 4

stats		    100
stats_style	    step cpu np nattempt ncoll nscoll nscheck

run 		    1000
Memory usage per proc in Mbytes:
  particles (ave,min,max) = 0 0 0
  grid      (ave,min,max) = 1.51379 1.51379 1.51379
  surf      (ave,min,max) = 0.00257492 0.00257492 0.00257492
  modify    (ave,min,max) = 0 0 0
  total     (ave,min,max) = 1.51637 1.51637 1.51637
Step CPU Np Natt Ncoll Nscoll Nscheck 
       0            0        0        0        0        0        0 
     100  0.071661946    18414     1515      838       91     4612 
     200   0.23467412    27232     2815     1519       93     5931 
     300   0.44453226    30937     3455     1901      123     6242 
     400   0.67485773    32909     3739     1961       83     6223 
     500   0.90066775    33333     3867     1993      111     6349 
     600    1.1973985    33794     3932     2054      107     6546 
     700    1.4626689    33651     3887     2057      106     6292 
     800    1.7190141    33776     3970     2085      104     6572 
     900    1.9875472    33554     3905     2020       98     6387 
    1000    2.2144985    33490     3929     2007      122     6559 
Loop time of 2.21455 on 1 procs for 1000 steps with 33490 particles
Performance: 451.558 timesteps/s, 15.123 Mparticle-step/s

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Move    | 1.3824     | 1.3824     | 1.3824     |   0.0 | 62.42
Coll    | 0.50603    | 0.50603    | 0.50603    |   0.0 | 22.85
Sort    | 0.096994   | 0.096994   | 0.096994   |   0.0 |  4.38
Comm    | 0.18227    | 0.18227    | 0.18227    |   0.0 |  8.23
Modify  | 0.042936   | 0.042936   | 0.042936   |   0.0 |  1.94
Output  | 0.00075041 | 0.00075041 | 0.00075041 |   0.0 |  0.03
MPI Sync| 0.002636   | 0.002636   | 0.002636   |   0.0 |  0.12
Other   |            | 0.0005121  |            |       |  0.02

Particle moves    = 29868623 (29.9M)
Cells touched     = 33636527 (33.6M)
Particle comms    = 0 (0K)
Boundary collides = 81305 (81.3K)
Boundary exits    = 133619 (0.134M)
SurfColl checks   = 5867010 (5.87M)
SurfColl occurs   = 98981 (99K)
Surf reactions    = 0 (0K)
Collide attempts  = 3312730 (3.31M)
Collide occurs    = 1736429 (1.74M)
Reactions         = 0 (0K)
Particles stuck   = 0
Axisymm bad moves = 0

Particle-moves/CPUsec/proc: 1.34874e+07
Particle-moves/step: 29868.6
Cell-touches/particle/step: 1.12615
Particle comm iterations/step: 1
Particle fraction communicated: 0
Particle fraction colliding with boundary: 0.00272209
Particle fraction exiting boundary: 0.00447356
Surface-checks/particle/step: 0.196427
Surface-collisions/particle/step: 0.00331388
Surf-reactions/particle/step: 0
Collision-attempts/particle/step: 0.11091
Collisions/particle/step: 0.0581356
Reactions/particle/step: 0

Particles: 33490 ave 33490 max 33490 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Cells:      200 ave 200 max 200 min
Histogram: 1 0 0 0 0 0 0 0 0 0
GhostCell: 0 ave 0 max 0 min
Histogram: 1 0 0 0 0 0 0 0 0 0
EmptyCell: 0 ave 0 max 0 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Surfs:    25 ave 25 max 25 min
Histogram: 1 0 0 0 0 0 0 0 0 0
GhostSurf: 0 ave 0 max 0 min
Histogram: 1 0 0 0 0 0 0 0 0 0
