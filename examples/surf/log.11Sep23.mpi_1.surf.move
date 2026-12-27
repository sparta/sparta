SPARTA (27 Aug 2026)
Running on 1 MPI task(s)
################################################################################
# 2d flow around a circle
#
# Note:
#  - The "comm/sort" option to the "global" command is used to match MPI runs.
#  - The "twopass" option is used to match Kokkos runs.
# The "comm/sort" and "twopass" options should not be used for production runs.
################################################################################

seed	    	    12345
dimension   	    2
global              gridcut 0.0 comm/sort yes

boundary	    o r p

create_box  	    0 10 0 10 -0.5 0.5
Created orthogonal box = (0 0 -0.5) to (10 10 0.5)
create_grid 	    10 10 1
Created 100 child grid cells
  CPU time = 0.000756209 secs
  create/ghost percent = 95.3529 4.64713
balance_grid        rcb cell
Balance grid migrated 0 cells
  CPU time = 0.0001076 secs
  reassign/sort/migrate/ghost percent = 75.3188 0.252788 14.9247 9.50372

global		    nrho 1.0 fnum 0.001

species		    air.species N O
mixture		    air N O vstream 100.0 0 0

read_surf           data.circle origin 5 5 0 trans 0.0 2.0 0.0                     scale 0.33 0.33 1 group 1
  50 lines
  4.01 5.99 xlo xhi
  6.01195 7.98805 ylo yhi
  0 0 zlo zhi
  0.124325 min line length
  4 0 = cells overlapping surfs, overlap cells with unmarked corner pts
  96 0 4 = cells outside/inside/overlapping surfs
  4 = surf cells with 1,2,etc splits
  96.929 96.929 = cell-wise and global flow volume
  CPU time = 0.000438842 secs
  read/check/sort/surf2grid/ghost/inout/particle percent = 14.889 25.7227 0.648525 53.1945 5.54528 6.80974 0.035776
  surf2grid time = 0.00023344 secs
  map/comm1/comm2/comm3/comm4/split percent = 43.2308 8.90893 5.48235 3.90936 23.7179 12.3766
surf_collide	    1 diffuse 300.0 0.0
surf_modify         all collide 1

collide             vss air air.vss

fix		    in emit/face air xlo twopass

timestep 	    0.0001

#dump                2 image all 50 image.*.ppm type type pdiam 0.1 #                    surf proc 0.01 size 512 512 zoom 1.75
#dump_modify	    2 pad 4

stats		    100
stats_style	    step cpu np nattempt ncoll nscoll nscheck
run 		    500
Memory usage per proc in Mbytes:
  particles (ave,min,max) = 0 0 0
  grid      (ave,min,max) = 1.51379 1.51379 1.51379
  surf      (ave,min,max) = 0.00514984 0.00514984 0.00514984
  modify    (ave,min,max) = 0 0 0
  total     (ave,min,max) = 1.51894 1.51894 1.51894
Step CPU Np Natt Ncoll Nscoll Nscheck 
       0            0        0        0        0        0        0 
     100  0.020401853    20911        0        0       18     3024 
     200  0.068137224    35957        0        0       55     6468 
     300     0.160692    43713        0        0       63     8302 
     400   0.25116396    48048        0        0       53     8022 
     500     0.333629    50620        0        0       61     9562 
Loop time of 0.33369 on 1 procs for 500 steps with 50620 particles
Performance: 1498.395 timesteps/s, 75.849 Mparticle-step/s

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Move    | 0.21988    | 0.21988    | 0.21988    |   0.0 | 65.89
Coll    | 0.033789   | 0.033789   | 0.033789   |   0.0 | 10.13
Sort    | 0.053892   | 0.053892   | 0.053892   |   0.0 | 16.15
Comm    | 0.0013966  | 0.0013966  | 0.0013966  |   0.0 |  0.42
Modify  | 0.023829   | 0.023829   | 0.023829   |   0.0 |  7.14
Output  | 0.00032243 | 0.00032243 | 0.00032243 |   0.0 |  0.10
MPI Sync| 0.00045857 | 0.00045857 | 0.00045857 |   0.0 |  0.14
Other   |            | 0.0001195  |            |       |  0.04

Particle moves    = 17627044 (17.6M)
Cells touched     = 18837731 (18.8M)
Particle comms    = 0 (0K)
Boundary collides = 59432 (59.4K)
Boundary exits    = 54741 (54.7K)
SurfColl checks   = 3028956 (3.03M)
SurfColl occurs   = 21713 (21.7K)
Surf reactions    = 0 (0K)
Collide attempts  = 0 (0K)
Collide occurs    = 0 (0K)
Reactions         = 0 (0K)
Particles stuck   = 0
Axisymm bad moves = 0

Particle-moves/CPUsec/proc: 5.28245e+07
Particle-moves/step: 35254.1
Cell-touches/particle/step: 1.06868
Particle comm iterations/step: 1
Particle fraction communicated: 0
Particle fraction colliding with boundary: 0.00337164
Particle fraction exiting boundary: 0.00310551
Surface-checks/particle/step: 0.171836
Surface-collisions/particle/step: 0.0012318
Surf-reactions/particle/step: 0
Collision-attempts/particle/step: 0
Collisions/particle/step: 0
Reactions/particle/step: 0

Particles: 50620 ave 50620 max 50620 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Cells:      100 ave 100 max 100 min
Histogram: 1 0 0 0 0 0 0 0 0 0
GhostCell: 0 ave 0 max 0 min
Histogram: 1 0 0 0 0 0 0 0 0 0
EmptyCell: 0 ave 0 max 0 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Surfs:    50 ave 50 max 50 min
Histogram: 1 0 0 0 0 0 0 0 0 0
GhostSurf: 0 ave 0 max 0 min
Histogram: 1 0 0 0 0 0 0 0 0 0

move_surf           all trans -1 0 0
Moving surfs ...
  4 0 = cells overlapping surfs, overlap cells with unmarked corner pts
  96 0 4 = cells outside/inside/overlapping surfs
  4 = surf cells with 1,2,etc splits
  96.929 96.929 = cell-wise and global flow volume
  1946 deleted particles
  CPU time = 0.000921673 secs
  sort/surf2grid/ghost/inout/particle percent = 26.6897 25.6205 3.20743 9.42818 35.0542
run 		    500
Memory usage per proc in Mbytes:
  particles (ave,min,max) = 6.25 6.25 6.25
  grid      (ave,min,max) = 1.51379 1.51379 1.51379
  surf      (ave,min,max) = 0.00514984 0.00514984 0.00514984
  modify    (ave,min,max) = 0 0 0
  total     (ave,min,max) = 7.76894 7.76894 7.76894
Step CPU Np Natt Ncoll Nscoll Nscheck 
     500            0    48674        0        0        0        0 
     600  0.083635331    50375        0        0       56     9338 
     700   0.17837678    51239        0        0       59     9772 
     800   0.27522503    52269        0        0       66     9632 
     900   0.38615506    52618        0        0       79    10234 
    1000   0.47394416    53019        0        0       72    10192 
Loop time of 0.474009 on 1 procs for 500 steps with 53019 particles
Performance: 1054.833 timesteps/s, 55.926 Mparticle-step/s

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Move    | 0.31268    | 0.31268    | 0.31268    |   0.0 | 65.97
Coll    | 0.047806   | 0.047806   | 0.047806   |   0.0 | 10.09
Sort    | 0.090895   | 0.090895   | 0.090895   |   0.0 | 19.18
Comm    | 0.0021438  | 0.0021438  | 0.0021438  |   0.0 |  0.45
Modify  | 0.019456   | 0.019456   | 0.019456   |   0.0 |  4.10
Output  | 0.00029475 | 0.00029475 | 0.00029475 |   0.0 |  0.06
MPI Sync| 0.00061459 | 0.00061459 | 0.00061459 |   0.0 |  0.13
Other   |            | 0.0001171  |            |       |  0.02

Particle moves    = 25864295 (25.9M)
Cells touched     = 27494930 (27.5M)
Particle comms    = 0 (0K)
Boundary collides = 85716 (85.7K)
Boundary exits    = 101015 (0.101M)
SurfColl checks   = 4690812 (4.69M)
SurfColl occurs   = 30630 (30.6K)
Surf reactions    = 0 (0K)
Collide attempts  = 0 (0K)
Collide occurs    = 0 (0K)
Reactions         = 0 (0K)
Particles stuck   = 0
Axisymm bad moves = 0

Particle-moves/CPUsec/proc: 5.4565e+07
Particle-moves/step: 51728.6
Cell-touches/particle/step: 1.06305
Particle comm iterations/step: 1
Particle fraction communicated: 0
Particle fraction colliding with boundary: 0.00331407
Particle fraction exiting boundary: 0.00390558
Surface-checks/particle/step: 0.181362
Surface-collisions/particle/step: 0.00118426
Surf-reactions/particle/step: 0
Collision-attempts/particle/step: 0
Collisions/particle/step: 0
Reactions/particle/step: 0

Particles: 53019 ave 53019 max 53019 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Cells:      100 ave 100 max 100 min
Histogram: 1 0 0 0 0 0 0 0 0 0
GhostCell: 0 ave 0 max 0 min
Histogram: 1 0 0 0 0 0 0 0 0 0
EmptyCell: 0 ave 0 max 0 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Surfs:    50 ave 50 max 50 min
Histogram: 1 0 0 0 0 0 0 0 0 0
GhostSurf: 0 ave 0 max 0 min
Histogram: 1 0 0 0 0 0 0 0 0 0

move_surf           all trans 0 -1 0
Moving surfs ...
  4 0 = cells overlapping surfs, overlap cells with unmarked corner pts
  96 0 4 = cells outside/inside/overlapping surfs
  4 = surf cells with 1,2,etc splits
  96.929 96.929 = cell-wise and global flow volume
  1507 deleted particles
  CPU time = 0.000754758 secs
  sort/surf2grid/ghost/inout/particle percent = 35.6445 26.3506 2.17301 2.43297 33.3989
run 		    500
Memory usage per proc in Mbytes:
  particles (ave,min,max) = 6.25 6.25 6.25
  grid      (ave,min,max) = 1.51379 1.51379 1.51379
  surf      (ave,min,max) = 0.00514984 0.00514984 0.00514984
  modify    (ave,min,max) = 0 0 0
  total     (ave,min,max) = 7.76894 7.76894 7.76894
Step CPU Np Natt Ncoll Nscoll Nscheck 
    1000            0    51512        0        0        0        0 
    1100   0.14160342    52131        0        0       65    10080 
    1200   0.23463936    52970        0        0       64     9380 
    1300   0.34623104    53441        0        0       58     9394 
    1400   0.43443538    53933        0        0       67     9968 
    1500   0.52880722    54049        0        0       59     9226 
Loop time of 0.52886 on 1 procs for 500 steps with 54049 particles
Performance: 945.429 timesteps/s, 51.100 Mparticle-step/s

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Move    | 0.34821    | 0.34821    | 0.34821    |   0.0 | 65.84
Coll    | 0.05213    | 0.05213    | 0.05213    |   0.0 |  9.86
Sort    | 0.1049     | 0.1049     | 0.1049     |   0.0 | 19.84
Comm    | 0.0024558  | 0.0024558  | 0.0024558  |   0.0 |  0.46
Modify  | 0.019907   | 0.019907   | 0.019907   |   0.0 |  3.76
Output  | 0.00033262 | 0.00033262 | 0.00033262 |   0.0 |  0.06
MPI Sync| 0.00078555 | 0.00078555 | 0.00078555 |   0.0 |  0.15
Other   |            | 0.0001342  |            |       |  0.03

Particle moves    = 26627712 (26.6M)
Cells touched     = 28268616 (28.3M)
Particle comms    = 0 (0K)
Boundary collides = 86605 (86.6K)
Boundary exits    = 102734 (0.103M)
SurfColl checks   = 4728766 (4.73M)
SurfColl occurs   = 30677 (30.7K)
Surf reactions    = 0 (0K)
Collide attempts  = 0 (0K)
Collide occurs    = 0 (0K)
Reactions         = 0 (0K)
Particles stuck   = 0
Axisymm bad moves = 0

Particle-moves/CPUsec/proc: 5.03492e+07
Particle-moves/step: 53255.4
Cell-touches/particle/step: 1.06162
Particle comm iterations/step: 1
Particle fraction communicated: 0
Particle fraction colliding with boundary: 0.00325244
Particle fraction exiting boundary: 0.00385816
Surface-checks/particle/step: 0.177588
Surface-collisions/particle/step: 0.00115207
Surf-reactions/particle/step: 0
Collision-attempts/particle/step: 0
Collisions/particle/step: 0
Reactions/particle/step: 0

Particles: 54049 ave 54049 max 54049 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Cells:      100 ave 100 max 100 min
Histogram: 1 0 0 0 0 0 0 0 0 0
GhostCell: 0 ave 0 max 0 min
Histogram: 1 0 0 0 0 0 0 0 0 0
EmptyCell: 0 ave 0 max 0 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Surfs:    50 ave 50 max 50 min
Histogram: 1 0 0 0 0 0 0 0 0 0
GhostSurf: 0 ave 0 max 0 min
Histogram: 1 0 0 0 0 0 0 0 0 0

move_surf           all trans 1 0 0
Moving surfs ...
  4 0 = cells overlapping surfs, overlap cells with unmarked corner pts
  96 0 4 = cells outside/inside/overlapping surfs
  4 = surf cells with 1,2,etc splits
  96.929 96.929 = cell-wise and global flow volume
  665 deleted particles
  CPU time = 0.000642171 secs
  sort/surf2grid/ghost/inout/particle percent = 35.6041 23.8848 4.03537 2.91262 33.5632
run 		    500
Memory usage per proc in Mbytes:
  particles (ave,min,max) = 6.25 6.25 6.25
  grid      (ave,min,max) = 1.51379 1.51379 1.51379
  surf      (ave,min,max) = 0.00514984 0.00514984 0.00514984
  modify    (ave,min,max) = 0 0 0
  total     (ave,min,max) = 7.76894 7.76894 7.76894
Step CPU Np Natt Ncoll Nscoll Nscheck 
    1500            0    53384        0        0        0        0 
    1600  0.083141566    54342        0        0       54     9310 
    1700    0.1927317    55593        0        0       65     9562 
    1800   0.28625398    56514        0        0       71    10178 
    1900   0.36863435    56845        0        0       53     9422 
    2000   0.44976717    57396        0        0       58     9954 
Loop time of 0.449816 on 1 procs for 500 steps with 57396 particles
Performance: 1111.566 timesteps/s, 63.799 Mparticle-step/s

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Move    | 0.29745    | 0.29745    | 0.29745    |   0.0 | 66.13
Coll    | 0.046545   | 0.046545   | 0.046545   |   0.0 | 10.35
Sort    | 0.085146   | 0.085146   | 0.085146   |   0.0 | 18.93
Comm    | 0.0018845  | 0.0018845  | 0.0018845  |   0.0 |  0.42
Modify  | 0.017767   | 0.017767   | 0.017767   |   0.0 |  3.95
Output  | 0.00031854 | 0.00031854 | 0.00031854 |   0.0 |  0.07
MPI Sync| 0.00060628 | 0.00060628 | 0.00060628 |   0.0 |  0.13
Other   |            | 9.948e-05  |            |       |  0.02

Particle moves    = 27968942 (28M)
Cells touched     = 29688094 (29.7M)
Particle comms    = 0 (0K)
Boundary collides = 92162 (92.2K)
Boundary exits    = 101401 (0.101M)
SurfColl checks   = 4646726 (4.65M)
SurfColl occurs   = 29848 (29.8K)
Surf reactions    = 0 (0K)
Collide attempts  = 0 (0K)
Collide occurs    = 0 (0K)
Reactions         = 0 (0K)
Particles stuck   = 0
Axisymm bad moves = 0

Particle-moves/CPUsec/proc: 6.21787e+07
Particle-moves/step: 55937.9
Cell-touches/particle/step: 1.06147
Particle comm iterations/step: 1
Particle fraction communicated: 0
Particle fraction colliding with boundary: 0.00329516
Particle fraction exiting boundary: 0.00362549
Surface-checks/particle/step: 0.166139
Surface-collisions/particle/step: 0.00106718
Surf-reactions/particle/step: 0
Collision-attempts/particle/step: 0
Collisions/particle/step: 0
Reactions/particle/step: 0

Particles: 57396 ave 57396 max 57396 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Cells:      100 ave 100 max 100 min
Histogram: 1 0 0 0 0 0 0 0 0 0
GhostCell: 0 ave 0 max 0 min
Histogram: 1 0 0 0 0 0 0 0 0 0
EmptyCell: 0 ave 0 max 0 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Surfs:    50 ave 50 max 50 min
Histogram: 1 0 0 0 0 0 0 0 0 0
GhostSurf: 0 ave 0 max 0 min
Histogram: 1 0 0 0 0 0 0 0 0 0

move_surf           all trans 0 1 0
Moving surfs ...
  4 0 = cells overlapping surfs, overlap cells with unmarked corner pts
  96 0 4 = cells outside/inside/overlapping surfs
  4 = surf cells with 1,2,etc splits
  96.929 96.929 = cell-wise and global flow volume
  1499 deleted particles
  CPU time = 0.000729172 secs
  sort/surf2grid/ghost/inout/particle percent = 37.3459 18.3046 7.45709 4.33835 32.554
run 		    500
Memory usage per proc in Mbytes:
  particles (ave,min,max) = 6.25 6.25 6.25
  grid      (ave,min,max) = 1.51379 1.51379 1.51379
  surf      (ave,min,max) = 0.00514984 0.00514984 0.00514984
  modify    (ave,min,max) = 0 0 0
  total     (ave,min,max) = 7.76894 7.76894 7.76894
Step CPU Np Natt Ncoll Nscoll Nscheck 
    2000            0    55897        0        0        0        0 
    2100  0.086499985    56544        0        0       59     9926 
    2200   0.20129825    57208        0        0       63    10150 
    2300   0.29546071    57589        0        0       72     9618 
    2400   0.38514865    57682        0        0       59    10108 
    2500   0.47022615    57968        0        0       71    10514 
Loop time of 0.470274 on 1 procs for 500 steps with 57968 particles
Performance: 1063.211 timesteps/s, 61.632 Mparticle-step/s

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Move    | 0.31058    | 0.31058    | 0.31058    |   0.0 | 66.04
Coll    | 0.048767   | 0.048767   | 0.048767   |   0.0 | 10.37
Sort    | 0.089698   | 0.089698   | 0.089698   |   0.0 | 19.07
Comm    | 0.0020001  | 0.0020001  | 0.0020001  |   0.0 |  0.43
Modify  | 0.018239   | 0.018239   | 0.018239   |   0.0 |  3.88
Output  | 0.00030102 | 0.00030102 | 0.00030102 |   0.0 |  0.06
MPI Sync| 0.00057626 | 0.00057626 | 0.00057626 |   0.0 |  0.12
Other   |            | 0.0001076  |            |       |  0.02

Particle moves    = 28706616 (28.7M)
Cells touched     = 30458837 (30.5M)
Particle comms    = 0 (0K)
Boundary collides = 94886 (94.9K)
Boundary exits    = 103294 (0.103M)
SurfColl checks   = 4781672 (4.78M)
SurfColl occurs   = 30864 (30.9K)
Surf reactions    = 0 (0K)
Collide attempts  = 0 (0K)
Collide occurs    = 0 (0K)
Reactions         = 0 (0K)
Particles stuck   = 0
Axisymm bad moves = 0

Particle-moves/CPUsec/proc: 6.10424e+07
Particle-moves/step: 57413.2
Cell-touches/particle/step: 1.06104
Particle comm iterations/step: 1
Particle fraction communicated: 0
Particle fraction colliding with boundary: 0.00330537
Particle fraction exiting boundary: 0.00359826
Surface-checks/particle/step: 0.16657
Surface-collisions/particle/step: 0.00107515
Surf-reactions/particle/step: 0
Collision-attempts/particle/step: 0
Collisions/particle/step: 0
Reactions/particle/step: 0

Particles: 57968 ave 57968 max 57968 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Cells:      100 ave 100 max 100 min
Histogram: 1 0 0 0 0 0 0 0 0 0
GhostCell: 0 ave 0 max 0 min
Histogram: 1 0 0 0 0 0 0 0 0 0
EmptyCell: 0 ave 0 max 0 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Surfs:    50 ave 50 max 50 min
Histogram: 1 0 0 0 0 0 0 0 0 0
GhostSurf: 0 ave 0 max 0 min
Histogram: 1 0 0 0 0 0 0 0 0 0
