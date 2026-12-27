SPARTA (27 Aug 2026)
Running on 4 MPI task(s)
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
WARNING: Could not acquire nearby ghost cells b/c grid partition is not clumped (/home/teichmann/sparta/src/grid.cpp:498)
Created 200 child grid cells
  CPU time = 0.000720679 secs
  create/ghost percent = 90.7591 9.24087
balance_grid        rcb cell
Balance grid migrated 120 cells
  CPU time = 0.000287275 secs
  reassign/sort/migrate/ghost percent = 62.5543 0.4393 18.4269 18.5794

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
  CPU time = 0.000713497 secs
  read/check/sort/surf2grid/ghost/inout/particle percent = 14.0609 34.422 0.400282 43.4028 7.71398 7.11888 0.135389
  surf2grid time = 0.000309678 secs
  map/comm1/comm2/comm3/comm4/split percent = 37.1176 12.8301 6.15833 9.06458 20.1968 10.8074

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
     100  0.055143375    18300     1500      761       86     4593 
     200   0.11658743    27268     2811     1518       87     5820 
     300   0.18117895    30710     3385     1793      118     6130 
     400   0.26280394    32507     3681     1913       98     6429 
     500   0.32878805    33027     3805     1969      103     6494 
     600   0.39978603    33459     3870     2055       91     6634 
     700   0.46909658    33486     3890     1995      113     6699 
     800   0.56167746    33754     3928     2054       97     6148 
     900   0.63587528    33696     3974     1992      109     6645 
    1000   0.71785749    33887     3993     2077      109     6608 
Loop time of 0.717908 on 4 procs for 1000 steps with 33887 particles
Performance: 1392.936 timesteps/s, 47.202 Mparticle-step/s

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Move    | 0.20818    | 0.29616    | 0.46317    |  18.7 | 41.25
Coll    | 0.060842   | 0.091298   | 0.13458    |   9.1 | 12.72
Sort    | 0.0081776  | 0.011298   | 0.017258   |   3.3 |  1.57
Comm    | 0.040665   | 0.044738   | 0.054968   |   2.8 |  6.23
Modify  | 0.00027965 | 0.0084374  | 0.032856   |  15.3 |  1.18
Output  | 0.00058376 | 0.00093823 | 0.0011943  |   0.0 |  0.13
MPI Sync| 0.014384   | 0.26494    | 0.3836     |  29.3 | 36.90
Other   |            | 0.0001015  |            |       |  0.01

Particle moves    = 29604985 (29.6M)
Cells touched     = 33493782 (33.5M)
Particle comms    = 404652 (0.405M)
Boundary collides = 81317 (81.3K)
Boundary exits    = 132366 (0.132M)
SurfColl checks   = 5887185 (5.89M)
SurfColl occurs   = 99042 (99K)
Surf reactions    = 0 (0K)
Collide attempts  = 3289948 (3.29M)
Collide occurs    = 1724104 (1.72M)
Reactions         = 0 (0K)
Particles stuck   = 0
Axisymm bad moves = 0

Particle-moves/CPUsec/proc: 1.03095e+07
Particle-moves/step: 29605
Cell-touches/particle/step: 1.13136
Particle comm iterations/step: 2.268
Particle fraction communicated: 0.0136684
Particle fraction colliding with boundary: 0.00274673
Particle fraction exiting boundary: 0.00447107
Surface-checks/particle/step: 0.198858
Surface-collisions/particle/step: 0.00334545
Surf-reactions/particle/step: 0
Collision-attempts/particle/step: 0.111128
Collisions/particle/step: 0.0582369
Reactions/particle/step: 0

Particles: 8471.75 ave 10921 max 6734 min
Histogram: 1 0 1 0 1 0 0 0 0 1
Cells:      50 ave 50 max 50 min
Histogram: 4 0 0 0 0 0 0 0 0 0
GhostCell: 15 ave 20 max 10 min
Histogram: 2 0 0 0 0 0 0 0 0 2
EmptyCell: 15 ave 20 max 10 min
Histogram: 2 0 0 0 0 0 0 0 0 2
Surfs:    25 ave 25 max 25 min
Histogram: 4 0 0 0 0 0 0 0 0 0
GhostSurf: 0 ave 0 max 0 min
Histogram: 4 0 0 0 0 0 0 0 0 0
