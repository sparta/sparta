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

boundary	    	o r p

create_box  	    0 10 0 10 -0.5 0.5
Created orthogonal box = (0 0 -0.5) to (10 10 0.5)
create_grid 	    20 20 1
Created 400 child grid cells
  CPU time = 0.000652598 secs
  create/ghost percent = 90.3731 9.62691
balance_grid        rcb cell
Balance grid migrated 0 cells
  CPU time = 0.000118469 secs
  reassign/sort/migrate/ghost percent = 60.7104 0.400105 14.4637 24.4258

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
  CPU time = 0.000484558 secs
  read/check/sort/surf2grid/ghost/inout/particle percent = 12.4957 17.5927 1.58536 59.6249 8.70133 8.66191 0.015478
  surf2grid time = 0.000288917 secs
  map/comm1/comm2/comm3/comm4/split percent = 33.4272 8.22416 10.0918 3.27291 25.247 16.6903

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
      10   1.9615e-05        0        0        0        0        0 
      20   3.9126e-05        0        0        0        0        0 
      30   7.0237e-05        0        0        0        0        0 
      40  0.000102944        0        0        0        0        0 
      50   0.00013794        0        0        0        0        0 
      60  0.000171796        0        0        0        0        0 
      70  0.000203226        0        0        0        0        0 
      80  0.000226536        0        0        0        0        0 
      90  0.000258896        0        0        0        0        0 
     100  0.002471852    10000        0        0        0        0 
     110  0.003527287    10000        0        0        0        2 
     120  0.004861877     9902        0        0       36      644 
     130  0.006173742     9187        0        0       98     1718 
     140  0.007508068     8141        0        0       84     2002 
     150  0.008852138     7201        0        0       91     1998 
     160  0.009953709     6454        0        0       76     1770 
     170  0.010894079     5859        0        0       58     1462 
     180  0.011740585     5390        0        0       34     1248 
     190  0.012584128     4920        0        0       36     1038 
     200  0.014930322    14543        0        0       22      930 
     210  0.016580811    14139        0        0       16      761 
     220   0.01820826    13671        0        0       60     1343 
     230  0.019981742    12583        0        0      122     2275 
     240  0.021688919    11299        0        0      108     2555 
     250  0.023232403    10062        0        0      118     2330 
     260  0.024691823     9120        0        0       82     2098 
     270  0.025941202     8288        0        0       64     1827 
     280  0.027021813     7558        0        0       53     1572 
     290  0.028011447     6937        0        0       42     1422 
     300  0.030306971    16293        0        0       46     1277 
     310  0.032026986    15756        0        0       32     1000 
     320  0.033769527    15090        0        0       71     1544 
     330  0.035670733    13934        0        0      110     2484 
     340  0.037698597    12572        0        0      120     2655 
     350  0.039653935    11335        0        0       94     2516 
     360  0.041275926    10264        0        0       66     2140 
     370  0.042651527     9355        0        0       74     1967 
     380  0.044217734     8538        0        0       47     1715 
     390  0.045895945     7800        0        0       63     1479 
     400   0.04982669    17123        0        0       35     1320 
     410  0.053505064    16503        0        0       28     1147 
     420    0.0563521    15803        0        0       48     1680 
     430  0.059200403    14559        0        0      141     2685 
     440  0.062342224    13122        0        0      113     2901 
     450  0.065937838    11796        0        0      112     2778 
     460  0.068138515    10735        0        0       79     2395 
     470  0.070248966     9792        0        0       61     2056 
     480  0.071850448     8964        0        0       59     1701 
     490  0.073275678     8218        0        0       44     1507 
     500  0.076289704    17540        0        0       42     1329 
Loop time of 0.0763184 on 1 procs for 500 steps with 17540 particles
Performance: 6551.503 timesteps/s, 114.913 Mparticle-step/s

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Move    | 0.063904   | 0.063904   | 0.063904   |   0.0 | 83.73
Coll    | 0          | 0          | 0          |   0.0 |  0.00
Sort    | 0          | 0          | 0          |   0.0 |  0.00
Comm    | 0.00038154 | 0.00038154 | 0.00038154 |   0.0 |  0.50
Modify  | 0.0093604  | 0.0093604  | 0.0093604  |   0.0 | 12.26
Output  | 0.0014262  | 0.0014262  | 0.0014262  |   0.0 |  1.87
MPI Sync| 0.00013206 | 0.00013206 | 0.00013206 |   0.0 |  0.17
Other   |            | 0.001114   |            |       |  1.46

Particle moves    = 4232064 (4.23M)
Cells touched     = 4782407 (4.78M)
Particle comms    = 0 (0K)
Boundary collides = 16029 (16K)
Boundary exits    = 7149 (7.15K)
SurfColl checks   = 684964 (0.685M)
SurfColl occurs   = 26815 (26.8K)
Surf reactions    = 26753 (26.8K)
Collide attempts  = 0 (0K)
Collide occurs    = 0 (0K)
Reactions         = 0 (0K)
Particles stuck   = 0
Axisymm bad moves = 0

Particle-moves/CPUsec/proc: 5.54528e+07
Particle-moves/step: 8464.13
Cell-touches/particle/step: 1.13004
Particle comm iterations/step: 1
Particle fraction communicated: 0
Particle fraction colliding with boundary: 0.00378751
Particle fraction exiting boundary: 0.00168925
Surface-checks/particle/step: 0.161851
Surface-collisions/particle/step: 0.00633615
Surf-reactions/particle/step: 0.0063215
Collision-attempts/particle/step: 0
Collisions/particle/step: 0
Reactions/particle/step: 0

Surface reaction tallies:
  id adsorb_test_gs2 style adsorb #-of-reactions 9
    reaction all: 26753
    reaction O(g) --> O(s): 19606
    reaction CO2(g) --> C(b) + 2O(g): 1
    reaction O(g) + O(s) --> CO2(g): 93
    reaction O(g) --> CO(s): 6083
    reaction O(g) --> CO(g): 593
    reaction O(g) + O(s) --> O(g) + O(g): 377

Particles: 17540 ave 17540 max 17540 min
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

