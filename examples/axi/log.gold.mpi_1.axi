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
  CPU time = 0.000878117 secs
  create/ghost percent = 93.0652 6.93484
balance_grid        rcb cell
Balance grid migrated 0 cells
  CPU time = 0.00015212 secs
  reassign/sort/migrate/ghost percent = 73.63 0.283329 12.6966 13.3901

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
  CPU time = 0.000572566 secs
  read/check/sort/surf2grid/ghost/inout/particle percent = 11.139 23.0487 1.01421 53.9222 10.876 6.19771 0.0230541
  surf2grid time = 0.00030874 secs
  map/comm1/comm2/comm3/comm4/split percent = 47.8655 5.47062 7.08719 3.43461 22.4114 10.561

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
     100  0.057929323    18379     1503      776       79     4705 
     200   0.20136786    27241     2766     1532      101     5727 
     300   0.42725624    30737     3391     1917      107     5994 
     400   0.61539838    32334     3673     2008      107     6195 
     500   0.80731139    32975     3763     2006       81     6231 
     600    1.0067953    33320     3845     1986       95     6276 
     700    1.2139986    33604     3952     2086      106     6544 
     800    1.4141628    33636     3925     2085      111     6504 
     900    1.5984217    33658     3908     1974      106     6468 
    1000    1.8151859    33807     3976     2006      105     6626 
Loop time of 1.81523 on 1 procs for 1000 steps with 33807 particles
Performance: 550.893 timesteps/s, 18.624 Mparticle-step/s

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Move    | 1.0066     | 1.0066     | 1.0066     |   0.0 | 55.45
Coll    | 0.58238    | 0.58238    | 0.58238    |   0.0 | 32.08
Sort    | 0.06072    | 0.06072    | 0.06072    |   0.0 |  3.35
Comm    | 0.12588    | 0.12588    | 0.12588    |   0.0 |  6.93
Modify  | 0.037875   | 0.037875   | 0.037875   |   0.0 |  2.09
Output  | 0.00056592 | 0.00056592 | 0.00056592 |   0.0 |  0.03
MPI Sync| 0.00089432 | 0.00089432 | 0.00089432 |   0.0 |  0.05
Other   |            | 0.0003398  |            |       |  0.02

Particle moves    = 29707399 (29.7M)
Cells touched     = 33461294 (33.5M)
Particle comms    = 0 (0K)
Boundary collides = 81062 (81.1K)
Boundary exits    = 132416 (0.132M)
SurfColl checks   = 5856822 (5.86M)
SurfColl occurs   = 99009 (99K)
Surf reactions    = 0 (0K)
Collide attempts  = 3267443 (3.27M)
Collide occurs    = 1721153 (1.72M)
Reactions         = 0 (0K)
Particles stuck   = 0
Axisymm bad moves = 0

Particle-moves/CPUsec/proc: 1.63656e+07
Particle-moves/step: 29707.4
Cell-touches/particle/step: 1.12636
Particle comm iterations/step: 1
Particle fraction communicated: 0
Particle fraction colliding with boundary: 0.00272868
Particle fraction exiting boundary: 0.00445734
Surface-checks/particle/step: 0.19715
Surface-collisions/particle/step: 0.00333281
Surf-reactions/particle/step: 0
Collision-attempts/particle/step: 0.109988
Collisions/particle/step: 0.0579368
Reactions/particle/step: 0

Particles: 33807 ave 33807 max 33807 min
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
