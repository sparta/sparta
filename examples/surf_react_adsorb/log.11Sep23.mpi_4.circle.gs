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

boundary	    	o r p

create_box  	    0 10 0 10 -0.5 0.5
Created orthogonal box = (0 0 -0.5) to (10 10 0.5)
create_grid 	    20 20 1
WARNING: Could not acquire nearby ghost cells b/c grid partition is not clumped (/home/teichmann/sparta/src/grid.cpp:498)
Created 400 child grid cells
  CPU time = 0.000612076 secs
  create/ghost percent = 95.7991 4.20095
balance_grid        rcb cell
Balance grid migrated 280 cells
  CPU time = 0.000311675 secs
  reassign/sort/migrate/ghost percent = 53.1525 0.455282 27.4876 18.9046

global		    	nrho 1.0 fnum 0.001

species		    	air.species O CO CO2 C
mixture		    	air O vstream 100.0 0 0

mixture             air O   frac 1.0
mixture             air CO  frac 0.0
mixture             air CO2 frac 0.0
mixture             air C   frac 0.0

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
  CPU time = 0.000501977 secs
  read/check/sort/surf2grid/ghost/inout/particle percent = 9.73909 15.6939 0.471735 45.2559 28.8394 9.27552 0.174709
  surf2grid time = 0.000227174 secs
  map/comm1/comm2/comm3/comm4/split percent = 37.0276 8.06034 6.60463 4.50184 30.9917 7.85653

surf_collide        1 cll 300.0 0.5 0.5 0.5 0.5

################################### SURF REACT ADSORB ######################################

#surf_react          adsorb_test_gs1 adsorb gs sample-GS_1.surf nsync 1 surf 1000 6.022e9 O CO
#surf_modify         all collide 1 react adsorb_test_gs1

surf_react          adsorb_test_gs2 adsorb gs sample-GS_2.surf nsync 1 surf 1000 6.022e9 O CO
surf_modify         all collide 1 react adsorb_test_gs2

############################################################################################

#collide            vss air air.vss

fix		    		in emit/face air xlo nevery 100 n 10000 perspecies no twopass # subsonic 0.1 NULL

timestep 	    	0.0001

#dump                2 image all 50 image.*.ppm type type pdiam 0.1 surf proc 0.01 size 512 512 zoom 1.75 gline yes 0.005
#dump_modify	     2 pad 4

stats		    	10
stats_style	    	step cpu np nattempt ncoll nscoll nscheck
run 		    	500
Memory usage per proc in Mbytes:
  particles (ave,min,max) = 0 0 0
  grid      (ave,min,max) = 1.51379 1.51379 1.51379
  surf      (ave,min,max) = 0.00514984 0.00514984 0.00514984
  modify    (ave,min,max) = 0 0 0
  total     (ave,min,max) = 1.51894 1.51894 1.51894
Step CPU Np Natt Ncoll Nscoll Nscheck 
       0            0        0        0        0        0        0 
      10    8.499e-05        0        0        0        0        0 
      20  0.000160859        0        0        0        0        0 
      30  0.000232045        0        0        0        0        0 
      40  0.000302414        0        0        0        0        0 
      50  0.000374306        0        0        0        0        0 
      60    0.0004451        0        0        0        0        0 
      70  0.000516394        0        0        0        0        0 
      80   0.00058585        0        0        0        0        0 
      90  0.000656797        0        0        0        0        0 
     100  0.002054314    10000        0        0        0        0 
     110  0.002579145    10000        0        0        0        2 
     120  0.003291705     9897        0        0       31      671 
     130  0.004151337     9137        0        0      111     1698 
     140  0.006192621     8141        0        0       89     1884 
     150  0.006870053     7240        0        0       95     1970 
     160  0.008177715     6500        0        0       74     1635 
     170  0.008880687     5955        0        0       52     1487 
     180  0.009446347     5472        0        0       44     1242 
     190  0.009965429     4987        0        0       35     1040 
     200  0.011346449    14598        0        0       27      883 
     210  0.012564395    14194        0        0       20      741 
     220  0.013851867    13732        0        0       50     1303 
     230  0.015036698    12649        0        0      120     2198 
     240  0.016327073    11360        0        0      101     2492 
     250  0.017404998    10176        0        0       72     2347 
     260  0.018387785     9205        0        0       67     2044 
     270  0.019236291     8368        0        0       60     1899 
     280  0.020083195     7643        0        0       51     1610 
     290  0.020745209     6976        0        0       37     1296 
     300  0.022224144    16406        0        0       38     1184 
     310  0.023460076    15845        0        0       31      952 
     320  0.024696751    15209        0        0       65     1547 
     330  0.026011851    14011        0        0      123     2612 
     340  0.027297608    12535        0        0      127     2739 
     350  0.028529018    11287        0        0      111     2685 
     360  0.029605173    10168        0        0       77     2224 
     370  0.030488532     9169        0        0       66     1966 
     380  0.031264295     8410        0        0       48     1678 
     390  0.032011512     7743        0        0       34     1452 
     400   0.03348099    17063        0        0       41     1290 
     410  0.034699509    16454        0        0       35     1192 
     420  0.035976872    15753        0        0       72     1686 
     430  0.037379076    14536        0        0      131     2602 
     440  0.038705048    13141        0        0      135     3012 
     450  0.040174579    11792        0        0      104     2632 
     460   0.04120118    10695        0        0       87     2399 
     470  0.041925441     9759        0        0       60     2001 
     480  0.042546646     8976        0        0       49     1735 
     490  0.043118948     8254        0        0       42     1643 
     500  0.044635508    17572        0        0       43     1534 
Loop time of 0.0446832 on 4 procs for 500 steps with 17572 particles
Performance: 11189.876 timesteps/s, 196.629 Mparticle-step/s

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Move    | 0.0041217  | 0.015559   | 0.030458   |   8.8 | 34.82
Coll    | 0          | 0          | 0          |   0.0 |  0.00
Sort    | 0          | 0          | 0          |   0.0 |  0.00
Comm    | 0.0033678  | 0.0036727  | 0.0039782  |   0.5 |  8.22
Modify  | 3.2486e-05 | 0.0020848  | 0.0043429  |   4.5 |  4.67
Output  | 0.00055413 | 0.00073833 | 0.0012888  |   0.0 |  1.65
MPI Sync| 0.0014408  | 0.019444   | 0.033392   |   9.7 | 43.51
Other   |            | 0.003185   |            |       |  7.13

Particle moves    = 4206844 (4.21M)
Cells touched     = 4790550 (4.79M)
Particle comms    = 17593 (17.6K)
Boundary collides = 16022 (16K)
Boundary exits    = 7247 (7.25K)
SurfColl checks   = 687846 (0.688M)
SurfColl occurs   = 26594 (26.6K)
Surf reactions    = 26536 (26.5K)
Collide attempts  = 0 (0K)
Collide occurs    = 0 (0K)
Reactions         = 0 (0K)
Particles stuck   = 0
Axisymm bad moves = 0

Particle-moves/CPUsec/proc: 2.3537e+07
Particle-moves/step: 8413.69
Cell-touches/particle/step: 1.13875
Particle comm iterations/step: 1.802
Particle fraction communicated: 0.00418199
Particle fraction colliding with boundary: 0.00380856
Particle fraction exiting boundary: 0.00172267
Surface-checks/particle/step: 0.163506
Surface-collisions/particle/step: 0.0063216
Surf-reactions/particle/step: 0.00630782
Collision-attempts/particle/step: 0
Collisions/particle/step: 0
Reactions/particle/step: 0

Surface reaction tallies:
  id adsorb_test_gs2 style adsorb #-of-reactions 9
    reaction all: 26536
    reaction O(g) --> O(s): 19559
    reaction CO2(g) --> C(b) + 2O(g): 2
    reaction O(g) + O(s) --> CO2(g): 83
    reaction O(g) --> CO(s): 5956
    reaction O(g) --> CO(g): 604
    reaction O(g) + O(s) --> O(g) + O(g): 332

Particles: 4393 ave 7429 max 1395 min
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

