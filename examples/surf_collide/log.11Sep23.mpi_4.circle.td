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
create_grid 	    20 20 1
WARNING: Could not acquire nearby ghost cells b/c grid partition is not clumped (/home/teichmann/sparta/src/grid.cpp:498)
Created 400 child grid cells
  CPU time = 0.0014643 secs
  create/ghost percent = 94.4129 5.58713
balance_grid        rcb cell
Balance grid migrated 280 cells
  CPU time = 0.000895297 secs
  reassign/sort/migrate/ghost percent = 47.5513 0.281918 38.8001 13.3667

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
  CPU time = 0.0014162 secs
  read/check/sort/surf2grid/ghost/inout/particle percent = 12.18 14.6199 0.372122 64.8277 8.00033 7.89018 0.138398
  surf2grid time = 0.000918093 secs
  map/comm1/comm2/comm3/comm4/split percent = 18.3855 27.2375 7.64846 3.7933 24.549 7.21289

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
     100  0.024743557    18974        0        0      126     4081 
     200  0.070838581    28365        0        0      176     5716 
     300   0.12106419    32180        0        0      188     6469 
     400   0.17151158    33800        0        0      178     6578 
     500   0.22271577    34591        0        0      204     6831 
     600   0.27538264    34954        0        0      189     6800 
     700   0.32820131    35072        0        0      197     6912 
     800   0.38713317    35358        0        0      196     7028 
     900   0.44333824    35615        0        0      210     7190 
    1000   0.49733488    35665        0        0      186     7218 
Loop time of 0.497391 on 4 procs for 1000 steps with 35665 particles
Performance: 2010.492 timesteps/s, 71.704 Mparticle-step/s

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Move    | 0.067774   | 0.18725    | 0.30893    |  27.4 | 37.65
Coll    | 0.010401   | 0.021382   | 0.032336   |   7.4 |  4.30
Sort    | 0.011433   | 0.028292   | 0.045709   |   9.9 |  5.69
Comm    | 0.022774   | 0.024868   | 0.026901   |   1.3 |  5.00
Modify  | 0.00058651 | 0.014313   | 0.028229   |  11.5 |  2.88
Output  | 0.00030493 | 0.00076887 | 0.00097576 |   0.0 |  0.15
MPI Sync| 0.055121   | 0.22031    | 0.38292    |  34.5 | 44.29
Other   |            | 0.0002015  |            |       |  0.04

Particle moves    = 30884719 (30.9M)
Cells touched     = 35940479 (35.9M)
Particle comms    = 143091 (0.143M)
Boundary collides = 171773 (0.172M)
Boundary exits    = 175087 (0.175M)
SurfColl checks   = 6062151 (6.06M)
SurfColl occurs   = 172835 (0.173M)
Surf reactions    = 0 (0K)
Collide attempts  = 0 (0K)
Collide occurs    = 0 (0K)
Reactions         = 0 (0K)
Particles stuck   = 0
Axisymm bad moves = 0

Particle-moves/CPUsec/proc: 1.55234e+07
Particle-moves/step: 30884.7
Cell-touches/particle/step: 1.1637
Particle comm iterations/step: 2.125
Particle fraction communicated: 0.00463307
Particle fraction colliding with boundary: 0.00556175
Particle fraction exiting boundary: 0.00566905
Surface-checks/particle/step: 0.196283
Surface-collisions/particle/step: 0.00559613
Surf-reactions/particle/step: 0
Collision-attempts/particle/step: 0
Collisions/particle/step: 0
Reactions/particle/step: 0

Particles: 8916.25 ave 14113 max 3820 min
Histogram: 2 0 0 0 0 0 0 0 0 2
Cells:      100 ave 100 max 100 min
Histogram: 4 0 0 0 0 0 0 0 0 0
GhostCell: 21 ave 21 max 21 min
Histogram: 4 0 0 0 0 0 0 0 0 0
EmptyCell: 21 ave 21 max 21 min
Histogram: 4 0 0 0 0 0 0 0 0 0
Surfs:    50 ave 50 max 50 min
Histogram: 4 0 0 0 0 0 0 0 0 0
GhostSurf: 0 ave 0 max 0 min
Histogram: 4 0 0 0 0 0 0 0 0 0

