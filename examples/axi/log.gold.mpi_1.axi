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
  CPU time = 0.000690641 secs
  create/ghost percent = 93.0124 6.98757
balance_grid        rcb cell
Balance grid migrated 0 cells
  CPU time = 0.000109102 secs
  reassign/sort/migrate/ghost percent = 74.9684 0.362047 11.9439 12.7257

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
  CPU time = 0.000321251 secs
  read/check/sort/surf2grid/ghost/inout/particle percent = 10.1942 22.1733 0.867235 61.644 5.12123 5.50131 0.0230349
  surf2grid time = 0.000198032 secs
  map/comm1/comm2/comm3/comm4/split percent = 34.4808 5.63444 7.11703 2.69805 38.8311 8.61679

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
     100    0.0642222    18260     1510      756       99     4808 
     200   0.22960746    27153     2798     1503      112     6034 
     300   0.44238364    30862     3486     1861      104     6244 
     400   0.67467329    32544     3684     1897      106     6156 
     500   0.95933841    33556     3903     2036      117     6414 
     600    1.1506849    33642     3902     2051       92     6190 
     700    1.3342473    33694     3941     2028      138     6761 
     800     1.516506    33866     4005     2084       91     6543 
     900    1.6992213    33475     3938     1999      114     6680 
    1000    1.8836387    33884     4018     2059      130     6716 
Loop time of 1.88374 on 1 procs for 1000 steps with 33884 particles
Performance: 530.860 timesteps/s, 17.988 Mparticle-step/s

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Move    | 1.0434     | 1.0434     | 1.0434     |   0.0 | 55.39
Coll    | 0.60241    | 0.60241    | 0.60241    |   0.0 | 31.98
Sort    | 0.066656   | 0.066656   | 0.066656   |   0.0 |  3.54
Comm    | 0.13081    | 0.13081    | 0.13081    |   0.0 |  6.94
Modify  | 0.038442   | 0.038442   | 0.038442   |   0.0 |  2.04
Output  | 0.00098355 | 0.00098355 | 0.00098355 |   0.0 |  0.05
MPI Sync| 0.00081342 | 0.00081342 | 0.00081342 |   0.0 |  0.04
Other   |            | 0.0002461  |            |       |  0.01

Particle moves    = 29822799 (29.8M)
Cells touched     = 33587926 (33.6M)
Particle comms    = 0 (0K)
Boundary collides = 81613 (81.6K)
Boundary exits    = 132869 (0.133M)
SurfColl checks   = 5889586 (5.89M)
SurfColl occurs   = 99381 (99.4K)
Surf reactions    = 0 (0K)
Collide attempts  = 3318966 (3.32M)
Collide occurs    = 1731126 (1.73M)
Reactions         = 0 (0K)
Particles stuck   = 0
Axisymm bad moves = 0

Particle-moves/CPUsec/proc: 1.58317e+07
Particle-moves/step: 29822.8
Cell-touches/particle/step: 1.12625
Particle comm iterations/step: 1
Particle fraction communicated: 0
Particle fraction colliding with boundary: 0.0027366
Particle fraction exiting boundary: 0.00445528
Surface-checks/particle/step: 0.197486
Surface-collisions/particle/step: 0.00333238
Surf-reactions/particle/step: 0
Collision-attempts/particle/step: 0.11129
Collisions/particle/step: 0.0580471
Reactions/particle/step: 0

Particles: 33884 ave 33884 max 33884 min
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
