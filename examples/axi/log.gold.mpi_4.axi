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
WARNING: Could not acquire nearby ghost cells b/c grid partition is not clumped (/home/user/sparta/src/grid.cpp:498)
Created 200 child grid cells
  CPU time = 0.000783089 secs
  create/ghost percent = 90.9658 9.03422
balance_grid        rcb cell
Balance grid migrated 120 cells
  CPU time = 0.000368603 secs
  reassign/sort/migrate/ghost percent = 50.658 0.559681 33.7501 15.0322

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
  CPU time = 0.000563986 secs
  read/check/sort/surf2grid/ghost/inout/particle percent = 9.3052 22.527 0.45533 59.8694 7.8431 8.8832 0.165962
  surf2grid time = 0.000337655 secs
  map/comm1/comm2/comm3/comm4/split percent = 52.6161 4.94499 3.79292 4.89879 21.2436 8.51579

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
     100  0.035209362    18302     1508      806      123     4903 
     200  0.088332333    27167     2816     1503       97     5594 
     300   0.14617266    30804     3480     1864       90     6332 
     400   0.21750351    32237     3678     1932      108     6340 
     500   0.27433617    32880     3825     2006      110     6320 
     600   0.33061625    33511     3924     2023      100     6380 
     700    0.3880886    33502     3950     2027      103     6512 
     800   0.44519451    33467     3935     2002       91     6372 
     900   0.50880216    33793     3976     2054       92     6269 
    1000   0.57414037    33568     3939     2000       95     6401 
Loop time of 0.574215 on 4 procs for 1000 steps with 33568 particles
Performance: 1741.508 timesteps/s, 58.459 Mparticle-step/s

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Move    | 0.14693    | 0.2127     | 0.3314     |  16.0 | 37.04
Coll    | 0.062198   | 0.092943   | 0.13069    |   8.3 | 16.19
Sort    | 0.0048442  | 0.0065051  | 0.0098489  |   2.4 |  1.13
Comm    | 0.04061    | 0.047136   | 0.057869   |   3.0 |  8.21
Modify  | 0.000175   | 0.0066359  | 0.02595    |  13.7 |  1.16
Output  | 0.00092185 | 0.0013198  | 0.0016208  |   0.7 |  0.23
MPI Sync| 0.016789   | 0.20685    | 0.30701    |  25.8 | 36.02
Other   |            | 0.0001228  |            |       |  0.02

Particle moves    = 29526537 (29.5M)
Cells touched     = 33405942 (33.4M)
Particle comms    = 403258 (0.403M)
Boundary collides = 81409 (81.4K)
Boundary exits    = 131749 (0.132M)
SurfColl checks   = 5860391 (5.86M)
SurfColl occurs   = 98926 (98.9K)
Surf reactions    = 0 (0K)
Collide attempts  = 3299462 (3.3M)
Collide occurs    = 1720720 (1.72M)
Reactions         = 0 (0K)
Particles stuck   = 0
Axisymm bad moves = 0

Particle-moves/CPUsec/proc: 1.28552e+07
Particle-moves/step: 29526.5
Cell-touches/particle/step: 1.13139
Particle comm iterations/step: 2.26
Particle fraction communicated: 0.0136575
Particle fraction colliding with boundary: 0.00275715
Particle fraction exiting boundary: 0.00446205
Surface-checks/particle/step: 0.198479
Surface-collisions/particle/step: 0.00335041
Surf-reactions/particle/step: 0
Collision-attempts/particle/step: 0.111746
Collisions/particle/step: 0.0582771
Reactions/particle/step: 0

Particles: 8392 ave 10873 max 6547 min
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
