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
WARNING: Could not acquire nearby ghost cells b/c grid partition is not clumped (/home/user/sparta/src/grid.cpp:497)
Created 200 child grid cells
  CPU time = 0.00078809 secs
  create/ghost percent = 95.0597 4.9403
balance_grid        rcb cell
Balance grid migrated 120 cells
  CPU time = 0.000263093 secs
  reassign/sort/migrate/ghost percent = 62.7105 0.655282 17.0324 19.6018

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
  CPU time = 0.000408856 secs
  read/check/sort/surf2grid/ghost/inout/particle percent = 11.5757 22.041 0.518765 54.9433 10.9212 7.41802 0.169986
  surf2grid time = 0.000224639 secs
  map/comm1/comm2/comm3/comm4/split percent = 30.7694 7.86373 7.23027 4.16669 37.2442 6.21798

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
     100  0.035729386    18341     1506      780       72     4672 
     200   0.08914847    27428     2855     1517      110     5846 
     300   0.14435392    30622     3374     1844      107     6087 
     400   0.22825999    32266     3645     1900      102     6092 
     500   0.30978392    33058     3768     2016       79     6193 
     600   0.39177111    33479     3866     2033       86     6309 
     700    0.4698524    33579     3891     2012      114     6538 
     800   0.56789915    33809     3926     2055       94     6397 
     900   0.63827782    33766     3998     2099      103     6689 
    1000   0.69488844    33409     3926     2028       88     6302 
Loop time of 0.69496 on 4 procs for 1000 steps with 33409 particles
Performance: 1438.932 timesteps/s, 48.073 Mparticle-step/s

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Move    | 0.15668    | 0.2411     | 0.37778    |  16.9 | 34.69
Coll    | 0.061426   | 0.10564    | 0.15413    |  10.1 | 15.20
Sort    | 0.0054912  | 0.0077467  | 0.01236    |   3.1 |  1.11
Comm    | 0.040636   | 0.052035   | 0.067274   |   4.3 |  7.49
Modify  | 0.00016628 | 0.0077051  | 0.030197   |  14.8 |  1.11
Output  | 0.00075937 | 0.00093934 | 0.0011269  |   0.0 |  0.14
MPI Sync| 0.052059   | 0.27972    | 0.42274    |  26.1 | 40.25
Other   |            | 8.196e-05  |            |       |  0.01

Particle moves    = 29584849 (29.6M)
Cells touched     = 33473298 (33.5M)
Particle comms    = 404262 (0.404M)
Boundary collides = 80967 (81K)
Boundary exits    = 132678 (0.133M)
SurfColl checks   = 5863501 (5.86M)
SurfColl occurs   = 99117 (99.1K)
Surf reactions    = 0 (0K)
Collide attempts  = 3284531 (3.28M)
Collide occurs    = 1720381 (1.72M)
Reactions         = 0 (0K)
Particles stuck   = 0
Axisymm bad moves = 0

Particle-moves/CPUsec/proc: 1.06426e+07
Particle-moves/step: 29584.8
Cell-touches/particle/step: 1.13143
Particle comm iterations/step: 2.241
Particle fraction communicated: 0.0136645
Particle fraction colliding with boundary: 0.00273677
Particle fraction exiting boundary: 0.00448466
Surface-checks/particle/step: 0.198193
Surface-collisions/particle/step: 0.00335026
Surf-reactions/particle/step: 0
Collision-attempts/particle/step: 0.111021
Collisions/particle/step: 0.0581507
Reactions/particle/step: 0

Particles: 8352.25 ave 10903 max 6627 min
Histogram: 1 0 1 1 0 0 0 0 0 1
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
