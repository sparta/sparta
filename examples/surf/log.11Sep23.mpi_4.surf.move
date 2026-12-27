SPARTA (27 Aug 2026)
Running on 4 MPI task(s)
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
WARNING: Could not acquire nearby ghost cells b/c grid partition is not clumped (/home/teichmann/sparta/src/grid.cpp:498)
Created 100 child grid cells
  CPU time = 0.00169248 secs
  create/ghost percent = 91.9548 8.04516
balance_grid        rcb cell
Balance grid migrated 74 cells
  CPU time = 0.000786492 secs
  reassign/sort/migrate/ghost percent = 70.3127 0.266627 14.0922 15.3284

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
  CPU time = 0.00271706 secs
  read/check/sort/surf2grid/ghost/inout/particle percent = 14.1162 8.86963 0.142249 19.0884 57.7835 6.71016 0.063635
  surf2grid time = 0.000518644 secs
  map/comm1/comm2/comm3/comm4/split percent = 32.9544 13.5168 12.2689 6.83725 24.0128 6.45742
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
     100  0.028916324    20939        0        0       40     3920 
     200  0.090364679    36006        0        0       47     6496 
     300   0.14741982    43729        0        0       49     7280 
     400   0.21104094    48017        0        0       47     8680 
     500   0.28063579    50734        0        0       58     8778 
Loop time of 0.280825 on 4 procs for 500 steps with 50734 particles
Performance: 1780.465 timesteps/s, 90.330 Mparticle-step/s

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Move    | 0.054067   | 0.097362   | 0.16467    |  14.3 | 34.67
Coll    | 0.0086141  | 0.013893   | 0.018249   |   3.7 |  4.95
Sort    | 0.011706   | 0.022482   | 0.031114   |   5.4 |  8.01
Comm    | 0.024264   | 0.02841    | 0.031431   |   1.8 | 10.12
Modify  | 0.00051087 | 0.0096822  | 0.020765   |   9.4 |  3.45
Output  | 0.00019859 | 0.00041331 | 0.00051206 |   0.0 |  0.15
MPI Sync| 0.016047   | 0.10843    | 0.181      |  20.5 | 38.61
Other   |            | 0.0001542  |            |       |  0.05

Particle moves    = 17604892 (17.6M)
Cells touched     = 18871265 (18.9M)
Particle comms    = 122824 (0.123M)
Boundary collides = 59581 (59.6K)
Boundary exits    = 54660 (54.7K)
SurfColl checks   = 3003406 (3M)
SurfColl occurs   = 21452 (21.5K)
Surf reactions    = 0 (0K)
Collide attempts  = 0 (0K)
Collide occurs    = 0 (0K)
Reactions         = 0 (0K)
Particles stuck   = 0
Axisymm bad moves = 0

Particle-moves/CPUsec/proc: 1.56724e+07
Particle-moves/step: 35209.8
Cell-touches/particle/step: 1.07193
Particle comm iterations/step: 2.384
Particle fraction communicated: 0.0069767
Particle fraction colliding with boundary: 0.00338434
Particle fraction exiting boundary: 0.00310482
Surface-checks/particle/step: 0.170601
Surface-collisions/particle/step: 0.00121852
Surf-reactions/particle/step: 0
Collision-attempts/particle/step: 0
Collisions/particle/step: 0
Reactions/particle/step: 0

Particles: 12683.5 ave 16341 max 7968 min
Histogram: 1 0 0 1 0 0 0 0 0 2
Cells:      25 ave 25 max 25 min
Histogram: 4 0 0 0 0 0 0 0 0 0
GhostCell: 11 ave 11 max 11 min
Histogram: 4 0 0 0 0 0 0 0 0 0
EmptyCell: 11 ave 11 max 11 min
Histogram: 4 0 0 0 0 0 0 0 0 0
Surfs:    50 ave 50 max 50 min
Histogram: 4 0 0 0 0 0 0 0 0 0
GhostSurf: 0 ave 0 max 0 min
Histogram: 4 0 0 0 0 0 0 0 0 0

move_surf           all trans -1 0 0
Moving surfs ...
  4 0 = cells overlapping surfs, overlap cells with unmarked corner pts
  96 0 4 = cells outside/inside/overlapping surfs
  4 = surf cells with 1,2,etc splits
  96.929 96.929 = cell-wise and global flow volume
  1941 deleted particles
  CPU time = 0.000714801 secs
  sort/surf2grid/ghost/inout/particle percent = 13.9044 52.3157 7.91339 10.898 14.9685
run 		    500
Memory usage per proc in Mbytes:
  particles (ave,min,max) = 1.95312 1.5625 3.125
  grid      (ave,min,max) = 1.51379 1.51379 1.51379
  surf      (ave,min,max) = 0.00514984 0.00514984 0.00514984
  modify    (ave,min,max) = 0 0 0
  total     (ave,min,max) = 3.47207 3.08144 4.64394
Step CPU Np Natt Ncoll Nscoll Nscheck 
     500            0    48793        0        0        0        0 
     600  0.064420049    50298        0        0       67     9982 
     700   0.13495015    51443        0        0       61     9954 
     800   0.20080928    52175        0        0       44     9394 
     900    0.2749539    52719        0        0       60    10066 
    1000   0.34865502    53085        0        0       58     9576 
Loop time of 0.34872 on 4 procs for 500 steps with 53085 particles
Performance: 1433.813 timesteps/s, 76.114 Mparticle-step/s

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Move    | 0.084337   | 0.13926    | 0.22436    |  14.4 | 39.94
Coll    | 0.013679   | 0.019051   | 0.023276   |   3.0 |  5.46
Sort    | 0.024363   | 0.033855   | 0.042562   |   4.0 |  9.71
Comm    | 0.023728   | 0.026111   | 0.028133   |   1.2 |  7.49
Modify  | 0.00062399 | 0.0087102  | 0.017913   |   8.7 |  2.50
Output  | 0.00022833 | 0.00032751 | 0.00042381 |   0.0 |  0.09
MPI Sync| 0.017705   | 0.12119    | 0.20139    |  20.8 | 34.75
Other   |            | 0.0002079  |            |       |  0.06

Particle moves    = 25766579 (25.8M)
Cells touched     = 27494706 (27.5M)
Particle comms    = 169443 (0.169M)
Boundary collides = 85533 (85.5K)
Boundary exits    = 101084 (0.101M)
SurfColl checks   = 4733470 (4.73M)
SurfColl occurs   = 30791 (30.8K)
Surf reactions    = 0 (0K)
Collide attempts  = 0 (0K)
Collide occurs    = 0 (0K)
Reactions         = 0 (0K)
Particles stuck   = 0
Axisymm bad moves = 0

Particle-moves/CPUsec/proc: 1.84722e+07
Particle-moves/step: 51533.2
Cell-touches/particle/step: 1.06707
Particle comm iterations/step: 2.41
Particle fraction communicated: 0.00657608
Particle fraction colliding with boundary: 0.00331953
Particle fraction exiting boundary: 0.00392307
Surface-checks/particle/step: 0.183706
Surface-collisions/particle/step: 0.001195
Surf-reactions/particle/step: 0
Collision-attempts/particle/step: 0
Collisions/particle/step: 0
Reactions/particle/step: 0

Particles: 13271.2 ave 16360 max 9477 min
Histogram: 1 0 1 0 0 0 0 0 0 2
Cells:      25 ave 25 max 25 min
Histogram: 4 0 0 0 0 0 0 0 0 0
GhostCell: 11 ave 11 max 11 min
Histogram: 4 0 0 0 0 0 0 0 0 0
EmptyCell: 11 ave 11 max 11 min
Histogram: 4 0 0 0 0 0 0 0 0 0
Surfs:    50 ave 50 max 50 min
Histogram: 4 0 0 0 0 0 0 0 0 0
GhostSurf: 0 ave 0 max 0 min
Histogram: 4 0 0 0 0 0 0 0 0 0

move_surf           all trans 0 -1 0
Moving surfs ...
  4 0 = cells overlapping surfs, overlap cells with unmarked corner pts
  96 0 4 = cells outside/inside/overlapping surfs
  4 = surf cells with 1,2,etc splits
  96.929 96.929 = cell-wise and global flow volume
  1415 deleted particles
  CPU time = 0.000603755 secs
  sort/surf2grid/ghost/inout/particle percent = 21.4513 37.4163 13.9846 10.4234 16.7243
run 		    500
Memory usage per proc in Mbytes:
  particles (ave,min,max) = 2.34375 1.5625 3.125
  grid      (ave,min,max) = 1.51379 1.51379 1.51379
  surf      (ave,min,max) = 0.00514984 0.00514984 0.00514984
  modify    (ave,min,max) = 0 0 0
  total     (ave,min,max) = 3.86269 3.08144 4.64394
Step CPU Np Natt Ncoll Nscoll Nscheck 
    1000            0    51670        0        0        0        0 
    1100  0.075842213    52346        0        0       56     9282 
    1200   0.14962775    53174        0        0       66     9492 
    1300   0.21553574    53677        0        0       56     9394 
    1400   0.27849383    53907        0        0       68     9450 
    1500   0.33197387    54326        0        0       49     9016 
Loop time of 0.332041 on 4 procs for 500 steps with 54326 particles
Performance: 1505.838 timesteps/s, 81.806 Mparticle-step/s

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Move    | 0.087092   | 0.13719    | 0.21284    |  13.3 | 41.32
Coll    | 0.014273   | 0.018989   | 0.02345    |   2.7 |  5.72
Sort    | 0.02482    | 0.032713   | 0.040267   |   3.3 |  9.85
Comm    | 0.02325    | 0.025556   | 0.027701   |   1.2 |  7.70
Modify  | 0.00065525 | 0.0081255  | 0.015608   |   8.2 |  2.45
Output  | 0.00029151 | 0.00036259 | 0.00044449 |   0.0 |  0.11
MPI Sync| 0.017299   | 0.10893    | 0.18032    |  19.9 | 32.80
Other   |            | 0.0001791  |            |       |  0.05

Particle moves    = 26601398 (26.6M)
Cells touched     = 28351406 (28.4M)
Particle comms    = 172186 (0.172M)
Boundary collides = 87232 (87.2K)
Boundary exits    = 102649 (0.103M)
SurfColl checks   = 4715074 (4.72M)
SurfColl occurs   = 30316 (30.3K)
Surf reactions    = 0 (0K)
Collide attempts  = 0 (0K)
Collide occurs    = 0 (0K)
Reactions         = 0 (0K)
Particles stuck   = 0
Axisymm bad moves = 0

Particle-moves/CPUsec/proc: 2.00287e+07
Particle-moves/step: 53202.8
Cell-touches/particle/step: 1.06579
Particle comm iterations/step: 2.814
Particle fraction communicated: 0.00647282
Particle fraction colliding with boundary: 0.00327923
Particle fraction exiting boundary: 0.00385878
Surface-checks/particle/step: 0.177249
Surface-collisions/particle/step: 0.00113964
Surf-reactions/particle/step: 0
Collision-attempts/particle/step: 0
Collisions/particle/step: 0
Reactions/particle/step: 0

Particles: 13581.5 ave 16990 max 10223 min
Histogram: 1 1 0 0 0 0 0 0 1 1
Cells:      25 ave 25 max 25 min
Histogram: 4 0 0 0 0 0 0 0 0 0
GhostCell: 11 ave 11 max 11 min
Histogram: 4 0 0 0 0 0 0 0 0 0
EmptyCell: 11 ave 11 max 11 min
Histogram: 4 0 0 0 0 0 0 0 0 0
Surfs:    50 ave 50 max 50 min
Histogram: 4 0 0 0 0 0 0 0 0 0
GhostSurf: 0 ave 0 max 0 min
Histogram: 4 0 0 0 0 0 0 0 0 0

move_surf           all trans 1 0 0
Moving surfs ...
  4 0 = cells overlapping surfs, overlap cells with unmarked corner pts
  96 0 4 = cells outside/inside/overlapping surfs
  4 = surf cells with 1,2,etc splits
  96.929 96.929 = cell-wise and global flow volume
  688 deleted particles
  CPU time = 0.000648836 secs
  sort/surf2grid/ghost/inout/particle percent = 14.4862 40.5272 8.59061 12.2182 24.1778
run 		    500
Memory usage per proc in Mbytes:
  particles (ave,min,max) = 2.34375 1.5625 3.125
  grid      (ave,min,max) = 1.51379 1.51379 1.51379
  surf      (ave,min,max) = 0.00514984 0.00514984 0.00514984
  modify    (ave,min,max) = 0 0 0
  total     (ave,min,max) = 3.86269 3.08144 4.64394
Step CPU Np Natt Ncoll Nscoll Nscheck 
    1500            0    53638        0        0        0        0 
    1600  0.051696992    54503        0        0       66     9576 
    1700   0.11338417    55554        0        0       56     8652 
    1800   0.17032403    56560        0        0       61     9954 
    1900    0.2376903    56804        0        0       73    10052 
    2000   0.28826572    57238        0        0       66     9688 
Loop time of 0.288337 on 4 procs for 500 steps with 57238 particles
Performance: 1734.081 timesteps/s, 99.255 Mparticle-step/s

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Move    | 0.087843   | 0.12427    | 0.18438    |  11.2 | 43.10
Coll    | 0.011797   | 0.017955   | 0.022988   |   3.4 |  6.23
Sort    | 0.018755   | 0.028437   | 0.036146   |   4.2 |  9.86
Comm    | 0.015853   | 0.01698    | 0.017781   |   0.6 |  5.89
Modify  | 0.00044909 | 0.0074451  | 0.01458    |   8.1 |  2.58
Output  | 0.00019333 | 0.00031984 | 0.00045129 |   0.0 |  0.11
MPI Sync| 0.015919   | 0.0928     | 0.15073    |  18.5 | 32.18
Other   |            | 0.0001358  |            |       |  0.05

Particle moves    = 27879648 (27.9M)
Cells touched     = 29699283 (29.7M)
Particle comms    = 175810 (0.176M)
Boundary collides = 91890 (91.9K)
Boundary exits    = 101713 (0.102M)
SurfColl checks   = 4614316 (4.61M)
SurfColl occurs   = 29808 (29.8K)
Surf reactions    = 0 (0K)
Collide attempts  = 0 (0K)
Collide occurs    = 0 (0K)
Reactions         = 0 (0K)
Particles stuck   = 0
Axisymm bad moves = 0

Particle-moves/CPUsec/proc: 2.41728e+07
Particle-moves/step: 55759.3
Cell-touches/particle/step: 1.06527
Particle comm iterations/step: 2.854
Particle fraction communicated: 0.00630603
Particle fraction colliding with boundary: 0.00329595
Particle fraction exiting boundary: 0.00364829
Surface-checks/particle/step: 0.165508
Surface-collisions/particle/step: 0.00106917
Surf-reactions/particle/step: 0
Collision-attempts/particle/step: 0
Collisions/particle/step: 0
Reactions/particle/step: 0

Particles: 14309.5 ave 17897 max 9779 min
Histogram: 1 0 1 0 0 0 0 0 0 2
Cells:      25 ave 25 max 25 min
Histogram: 4 0 0 0 0 0 0 0 0 0
GhostCell: 11 ave 11 max 11 min
Histogram: 4 0 0 0 0 0 0 0 0 0
EmptyCell: 11 ave 11 max 11 min
Histogram: 4 0 0 0 0 0 0 0 0 0
Surfs:    50 ave 50 max 50 min
Histogram: 4 0 0 0 0 0 0 0 0 0
GhostSurf: 0 ave 0 max 0 min
Histogram: 4 0 0 0 0 0 0 0 0 0

move_surf           all trans 0 1 0
Moving surfs ...
  4 0 = cells overlapping surfs, overlap cells with unmarked corner pts
  96 0 4 = cells outside/inside/overlapping surfs
  4 = surf cells with 1,2,etc splits
  96.929 96.929 = cell-wise and global flow volume
  1527 deleted particles
  CPU time = 0.000523594 secs
  sort/surf2grid/ghost/inout/particle percent = 22.7722 41.1559 9.27914 13.8724 12.9203
run 		    500
Memory usage per proc in Mbytes:
  particles (ave,min,max) = 2.34375 1.5625 3.125
  grid      (ave,min,max) = 1.51379 1.51379 1.51379
  surf      (ave,min,max) = 0.00514984 0.00514984 0.00514984
  modify    (ave,min,max) = 0 0 0
  total     (ave,min,max) = 3.86269 3.08144 4.64394
Step CPU Np Natt Ncoll Nscoll Nscheck 
    2000            0    55711        0        0        0        0 
    2100  0.041129617    56515        0        0       49     8610 
    2200  0.085291969    57375        0        0       60    10066 
    2300   0.12934688    57613        0        0       66    10080 
    2400   0.17732196    57700        0        0       78    10262 
    2500   0.22546083    57747        0        0       56     9842 
Loop time of 0.22551 on 4 procs for 500 steps with 57747 particles
Performance: 2217.196 timesteps/s, 128.036 Mparticle-step/s

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Move    | 0.080059   | 0.10132    | 0.14976    |   9.0 | 44.93
Coll    | 0.01141    | 0.014868   | 0.017126   |   1.9 |  6.59
Sort    | 0.016759   | 0.021815   | 0.024973   |   2.1 |  9.67
Comm    | 0.011935   | 0.012836   | 0.013496   |   0.5 |  5.69
Modify  | 0.00034304 | 0.0058549  | 0.011453   |   7.2 |  2.60
Output  | 0.00013834 | 0.00027022 | 0.00039743 |   0.0 |  0.12
MPI Sync| 0.0087004  | 0.068442   | 0.10463    |  14.4 | 30.35
Other   |            | 0.0001041  |            |       |  0.05

Particle moves    = 28579348 (28.6M)
Cells touched     = 30434419 (30.4M)
Particle comms    = 179027 (0.179M)
Boundary collides = 94789 (94.8K)
Boundary exits    = 103273 (0.103M)
SurfColl checks   = 4807138 (4.81M)
SurfColl occurs   = 30835 (30.8K)
Surf reactions    = 0 (0K)
Collide attempts  = 0 (0K)
Collide occurs    = 0 (0K)
Reactions         = 0 (0K)
Particles stuck   = 0
Axisymm bad moves = 0

Particle-moves/CPUsec/proc: 3.1683e+07
Particle-moves/step: 57158.7
Cell-touches/particle/step: 1.06491
Particle comm iterations/step: 2.504
Particle fraction communicated: 0.00626421
Particle fraction colliding with boundary: 0.0033167
Particle fraction exiting boundary: 0.00361355
Surface-checks/particle/step: 0.168203
Surface-collisions/particle/step: 0.00107893
Surf-reactions/particle/step: 0
Collision-attempts/particle/step: 0
Collisions/particle/step: 0
Reactions/particle/step: 0

Particles: 14436.8 ave 18261 max 9511 min
Histogram: 1 0 0 1 0 0 0 0 0 2
Cells:      25 ave 25 max 25 min
Histogram: 4 0 0 0 0 0 0 0 0 0
GhostCell: 11 ave 11 max 11 min
Histogram: 4 0 0 0 0 0 0 0 0 0
EmptyCell: 11 ave 11 max 11 min
Histogram: 4 0 0 0 0 0 0 0 0 0
Surfs:    50 ave 50 max 50 min
Histogram: 4 0 0 0 0 0 0 0 0 0
GhostSurf: 0 ave 0 max 0 min
Histogram: 4 0 0 0 0 0 0 0 0 0
