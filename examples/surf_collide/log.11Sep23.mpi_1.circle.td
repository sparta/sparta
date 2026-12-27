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
create_grid 	    20 20 1
Created 400 child grid cells
  CPU time = 0.000719521 secs
  create/ghost percent = 89.7935 10.2065
balance_grid        rcb cell
Balance grid migrated 0 cells
  CPU time = 0.000145747 secs
  reassign/sort/migrate/ghost percent = 65.1856 0.430884 12.1121 22.2715

global		    nrho 1.0 fnum 0.001

species		    air.species N O
mixture		    air N O vstream 100.0 0 0

read_surf           data.circle
  50 lines
  2 8 xlo xhi
  2.00592 7.99408 ylo yhi
  0 0 zlo zhi
  0.376743 min line length
  48 0 = cells overlapping surfs, overlap cells with unmarked corner pts
  264 88 48 = cells outside/inside/overlapping surfs
  48 = surf cells with 1,2,etc splits
  71.8 71.8 = cell-wise and global flow volume
  CPU time = 0.00052798 secs
  read/check/sort/surf2grid/ghost/inout/particle percent = 14.9222 18.939 1.20914 57.781 7.14876 6.30251 0.0143945
  surf2grid time = 0.000305072 secs
  map/comm1/comm2/comm3/comm4/split percent = 35.0734 9.23028 11.7326 3.20777 24.2556 13.8187

surf_collide	    1 td 1000.0 #barrier 1000
#surf_collide	    1 td 500.0 bond 500 0 0
#surf_collide	    1 td 300.0 initenergy 0.01 0 0
#surf_collide	    1 td 1000.0 barrier 1000 bond 500 0 0 initenergy 0.01 0 0

surf_modify         all collide 1

collide             vss air air.vss

fix		    in emit/face air xlo twopass # subsonic 0.1 NULL

timestep 	    0.0001

#dump                2 image all 50 image.*.ppm type type pdiam 0.1 #                    surf proc 0.01 size 512 512 zoom 1.75 #                    gline yes 0.005
#dump_modify	    2 pad 4

stats		    100
stats_style	    step cpu np nattempt ncoll nscoll nscheck
run 		    1000
Memory usage per proc in Mbytes:
  particles (ave,min,max) = 0 0 0
  grid      (ave,min,max) = 1.51379 1.51379 1.51379
  surf      (ave,min,max) = 0.00514984 0.00514984 0.00514984
  modify    (ave,min,max) = 0 0 0
  total     (ave,min,max) = 1.51894 1.51894 1.51894
Step CPU Np Natt Ncoll Nscoll Nscheck 
       0            0        0        0        0        0        0 
     100  0.023487422    19044        0        0      120     4032 
     200  0.084706404    28520        0        0      176     5751 
     300   0.17123795    32372        0        0      185     6508 
     400   0.23922175    33781        0        0      177     6363 
     500    0.3048359    34470        0        0      190     6646 
     600   0.37755228    34813        0        0      196     6857 
     700   0.47442156    35160        0        0      168     6725 
     800   0.54943371    35203        0        0      208     7211 
     900   0.61080098    35426        0        0      183     6831 
    1000   0.68741631    35443        0        0      205     6983 
Loop time of 0.687483 on 1 procs for 1000 steps with 35443 particles
Performance: 1454.581 timesteps/s, 51.555 Mparticle-step/s

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Move    | 0.50131    | 0.50131    | 0.50131    |   0.0 | 72.92
Coll    | 0.058593   | 0.058593   | 0.058593   |   0.0 |  8.52
Sort    | 0.082197   | 0.082197   | 0.082197   |   0.0 | 11.96
Comm    | 0.0031991  | 0.0031991  | 0.0031991  |   0.0 |  0.47
Modify  | 0.040649   | 0.040649   | 0.040649   |   0.0 |  5.91
Output  | 0.00059754 | 0.00059754 | 0.00059754 |   0.0 |  0.09
MPI Sync| 0.0007159  | 0.0007159  | 0.0007159  |   0.0 |  0.10
Other   |            | 0.0002254  |            |       |  0.03

Particle moves    = 31037371 (31M)
Cells touched     = 35917386 (35.9M)
Particle comms    = 0 (0K)
Boundary collides = 171547 (0.172M)
Boundary exits    = 175370 (0.175M)
SurfColl checks   = 6040407 (6.04M)
SurfColl occurs   = 172598 (0.173M)
Surf reactions    = 0 (0K)
Collide attempts  = 0 (0K)
Collide occurs    = 0 (0K)
Reactions         = 0 (0K)
Particles stuck   = 0
Axisymm bad moves = 0

Particle-moves/CPUsec/proc: 4.51464e+07
Particle-moves/step: 31037.4
Cell-touches/particle/step: 1.15723
Particle comm iterations/step: 1
Particle fraction communicated: 0
Particle fraction colliding with boundary: 0.00552711
Particle fraction exiting boundary: 0.00565029
Surface-checks/particle/step: 0.194617
Surface-collisions/particle/step: 0.00556097
Surf-reactions/particle/step: 0
Collision-attempts/particle/step: 0
Collisions/particle/step: 0
Reactions/particle/step: 0

Particles: 35443 ave 35443 max 35443 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Cells:      400 ave 400 max 400 min
Histogram: 1 0 0 0 0 0 0 0 0 0
GhostCell: 0 ave 0 max 0 min
Histogram: 1 0 0 0 0 0 0 0 0 0
EmptyCell: 0 ave 0 max 0 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Surfs:    50 ave 50 max 50 min
Histogram: 1 0 0 0 0 0 0 0 0 0
GhostSurf: 0 ave 0 max 0 min
Histogram: 1 0 0 0 0 0 0 0 0 0

