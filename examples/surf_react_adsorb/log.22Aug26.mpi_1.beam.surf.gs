SPARTA (27 Aug 2026)
Running on 1 MPI task(s)
################################################################################
# beam of particles striking the surface at an inclined angle
# free molecular flow (no collisions)
#
# Note:
#  - The "comm/sort" option to the "global" command is used to match MPI runs.
# The "comm/sort" option should not be used for production runs.
################################################################################

seed	    	    123456
dimension   	    3
global              gridcut 0.0 comm/sort yes

boundary	    	oo oo oo


create_box          -11 11 -11 11 0 10
Created orthogonal box = (-11 -11 0) to (11 11 10)
create_grid 	    2 2 2
Created 8 child grid cells
  CPU time = 0.000637986 secs
  create/ghost percent = 96.5308 3.4692
balance_grid        rcb cell
Balance grid migrated 0 cells
  CPU time = 8.9476e-05 secs
  reassign/sort/migrate/ghost percent = 79.9756 0.148643 15.4209 4.45483

global		    	nrho 1e10 fnum 1e6

species		    	air.species O CO CO2 O2 C
mixture		    	air O O2 vstream 0 1000 -1000

mixture             air O   frac 1.0
mixture             air CO  frac 0.0
mixture             air CO2 frac 0.0
mixture             air C   frac 0.0
mixture 			air O2 	frac 0.0


surf_collide        1 cll 300.0 0.5 0.5 0.5 0.5

read_surf			base_plate.surf
  12 triangles
  -11 11 xlo xhi
  -11 11 ylo yhi
  0 1 zlo zhi
  1 min triangle edge length
  11 min triangle area
  4 0 = cells overlapping surfs, overlap cells with unmarked corner pts
  4 0 4 = cells outside/inside/overlapping surfs
  4 = surf cells with 1,2,etc splits
  4356 4356 = cell-wise and global flow volume
  CPU time = 0.000444294 secs
  read/check/sort/surf2grid/ghost/inout/particle percent = 9.23037 28.7542 0.287197 54.3667 7.36157 2.2143 0.0168807
  surf2grid time = 0.000241548 secs
  map/comm1/comm2/comm3/comm4/split percent = 30.7748 7.86303 3.6117 2.68932 9.69869 41.6526

##################################### SURF REACT ADSORB ######################################
##################################### SURF OPTION ############################################

#surf_react        	 adsorb_test_gs1 adsorb gs sample-GS_1.surf nsync 1 surf 1000 6.022e18 O CO
#surf_modify 		 all collide 1 react adsorb_test_gs1

surf_react        	adsorb_test_gs2 adsorb gs sample-GS_2.surf nsync 1 surf 1000 6.022e18 O CO
surf_modify 		all collide 1 react adsorb_test_gs2

########################## BEAM ############################################################
# Beam at multiple points so that different processors handle the surface collisions

region              circle2 cylinder z  6 -10 1 INF INF
region              circle3 cylinder z -6 -10 1 INF INF

fix                 in2 emit/face/file air zhi data.beam beam_area_2 nevery 100 region circle2 twopass
fix                 in3 emit/face/file air zhi data.beam beam_area_3 nevery 100 region circle3 twopass

################################################################################################

#dump                2 image all 10 image.*.ppm type type pdiam 0.2 surf proc 0.01 size 512 512 zoom 1.75 gline no 0.005
#dump_modify	     	2 pad 4

timestep            0.0001

stats		    	10
stats_style	    	step cpu np nattempt ncoll nscoll nscheck
run 		    	1000
Memory usage per proc in Mbytes:
  particles (ave,min,max) = 0 0 0
  grid      (ave,min,max) = 1.51379 1.51379 1.51379
  surf      (ave,min,max) = 0.00151062 0.00151062 0.00151062
  modify    (ave,min,max) = 0 0 0
  total     (ave,min,max) = 1.5153 1.5153 1.5153
Step CPU Np Natt Ncoll Nscoll Nscheck 
       0            0        0        0        0        0        0 
      10   1.3849e-05        0        0        0        0        0 
      20   2.2817e-05        0        0        0        0        0 
      30   3.1483e-05        0        0        0        0        0 
      40   4.5764e-05        0        0        0        0        0 
      50   5.4439e-05        0        0        0        0        0 
      60   6.3033e-05        0        0        0        0        0 
      70   7.1721e-05        0        0        0        0        0 
      80   9.8282e-05        0        0        0        0        0 
      90  0.000124824        0        0        0        0        0 
     100  0.001583941     6312        0        0        0        0 
     110  0.002094773     6312        0        0        0        0 
     120  0.002588523     6312        0        0        0        0 
     130  0.003057012     6312        0        0        0        0 
     140  0.003535857     6312        0        0        0        0 
     150  0.004343636     6312        0        0        0    50288 
     160   0.00684976     6312        0        0        0    50496 
     170  0.009447291     6312        0        0        0    50496 
     180  0.011892196     6312        0        0        0    50496 
     190  0.015296645      190        0        0     6214    51232 
     200  0.016316936     6477        0        0        0     1104 
     210  0.016855182     6477        0        0        0     1104 
     220  0.017383777     6477        0        0        0     1112 
     230  0.017897918     6477        0        0        0     1096 
     240  0.018398506     6477        0        0        0     1088 
     250  0.019180236     6477        0        0        0    51496 
     260  0.021797302     6477        0        0        0    51664 
     270  0.024462916     6474        0        0        0    51560 
     280  0.027203452     6470        0        0        0    51480 
     290  0.030824642      348        0        0     6235    52304 
     300  0.031842278     6569        0        0        0     1872 
     310  0.032487567     6565        0        0        0     1848 
     320  0.033112093     6563        0        0        0     1832 
     330  0.033728462     6562        0        0        0     1784 
     340  0.034351295     6551        0        0        0     1656 
     350   0.03519985     6545        0        0        0    51616 
     360  0.037878053     6535        0        0        0    51648 
     370  0.041136863     6529        0        0        0    51512 
     380  0.043588605     6519        0        0        0    51360 
     390  0.047222869      403        0        0     6183    51856 
     400   0.04829333     6609        0        0        0     1920 
     410  0.048950922     6598        0        0        0     1840 
     420   0.04962271     6590        0        0        0     1768 
     430  0.050270216     6577        0        0        0     1656 
     440  0.050903205     6563        0        0        0     1552 
     450  0.051809698     6550        0        0        0    51192 
     460  0.054416399     6537        0        0        0    51360 
     470  0.057167546     6528        0        0        0    51240 
     480  0.059959784     6520        0        0        0    51152 
     490  0.063522428      478        0        0     6139    51840 
     500  0.064511665     6762        0        0        0     2168 
     510  0.065165817     6749        0        0        0     2088 
     520  0.065844813     6734        0        0        0     2024 
     530  0.066517076     6719        0        0        0     1944 
     540  0.067206959     6707        0        0        0     1808 
     550  0.068221507     6699        0        0        0    52368 
     560  0.070862145     6690        0        0        0    52408 
     570  0.073858813     6677        0        0        0    52256 
     580  0.076560162     6664        0        0        0    52064 
     590  0.080312107      503        0        0     6265    52832 
     600   0.08131643     6633        0        0        0     2264 
     610  0.082025726     6616        0        0        0     2160 
     620  0.082704294     6597        0        0        0     2048 
     630   0.08338681     6585        0        0        0     1968 
     640  0.084118597     6570        0        0        0     1824 
     650  0.085083243     6565        0        0        0    51008 
     660  0.087819793     6548        0        0        0    51176 
     670  0.090520297     6535        0        0        0    51008 
     680   0.09318233     6520        0        0        0    50840 
     690  0.096930404      528        0        0     6097    51640 
     700  0.097975701     6754        0        0        0     2296 
     710  0.098686963     6733        0        0        0     2192 
     720  0.099377276     6714        0        0        0     2088 
     730   0.10015715     6695        0        0        0     2016 
     740   0.10087425     6681        0        0        0     1912 
     750   0.10184569     6672        0        0        0    51936 
     760   0.10484551     6655        0        0        0    52048 
     770    0.1078067     6641        0        0        0    51856 
     780   0.11046701     6618        0        0        0    51672 
     790   0.11434881      499        0        0     6194    52256 
     800   0.11540437     6785        0        0        0     2168 
     810   0.11613944     6774        0        0        0     2080 
     820   0.11677773     6757        0        0        0     1992 
     830   0.11738459     6742        0        0        0     1840 
     840   0.11847119     6720        0        0        0     1688 
     850   0.11947055     6701        0        0        0    52208 
     860    0.1223055     6684        0        0        0    52272 
     870     0.124976     6674        0        0        0    52152 
     880   0.12755428     6657        0        0        0    52016 
     890   0.13126228      494        0        0     6261    52760 
     900   0.13236329     6718        0        0        0     2192 
     910   0.13303565     6705        0        0        0     2040 
     920   0.13376796     6687        0        0        0     1952 
     930    0.1345786     6665        0        0        0     1824 
     940   0.13529365     6649        0        0        0     1744 
     950   0.13632344     6635        0        0        0    51568 
     960   0.13889146     6623        0        0        0    51704 
     970   0.14158014     6606        0        0        0    51576 
     980   0.14408035     6593        0        0        0    51408 
     990   0.14759132      506        0        0     6179    52104 
    1000   0.14887404     6735        0        0        0     2168 
Loop time of 0.14892 on 1 procs for 1000 steps with 6735 particles
Performance: 6714.997 timesteps/s, 45.226 Mparticle-step/s

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Move    | 0.13573    | 0.13573    | 0.13573    |   0.0 | 91.14
Coll    | 0          | 0          | 0          |   0.0 |  0.00
Sort    | 0          | 0          | 0          |   0.0 |  0.00
Comm    | 0.00043606 | 0.00043606 | 0.00043606 |   0.0 |  0.29
Modify  | 0.0088926  | 0.0088926  | 0.0088926  |   0.0 |  5.97
Output  | 0.0025098  | 0.0025098  | 0.0025098  |   0.0 |  1.69
MPI Sync| 0.00020695 | 0.00020695 | 0.00020695 |   0.0 |  0.14
Other   |            | 0.001149   |            |       |  0.77

Particle moves    = 5425596 (5.43M)
Cells touched     = 5483945 (5.48M)
Particle comms    = 0 (0K)
Boundary collides = 0 (0K)
Boundary exits    = 954 (0.954K)
SurfColl checks   = 19910120 (19.9M)
SurfColl occurs   = 56676 (56.7K)
Surf reactions    = 56676 (56.7K)
Collide attempts  = 0 (0K)
Collide occurs    = 0 (0K)
Reactions         = 0 (0K)
Particles stuck   = 0
Axisymm bad moves = 0

Particle-moves/CPUsec/proc: 3.64329e+07
Particle-moves/step: 5425.6
Cell-touches/particle/step: 1.01075
Particle comm iterations/step: 1
Particle fraction communicated: 0
Particle fraction colliding with boundary: 0
Particle fraction exiting boundary: 0.000175833
Surface-checks/particle/step: 3.66967
Surface-collisions/particle/step: 0.010446
Surf-reactions/particle/step: 0.010446
Collision-attempts/particle/step: 0
Collisions/particle/step: 0
Reactions/particle/step: 0

Surface reaction tallies:
  id adsorb_test_gs2 style adsorb #-of-reactions 9
    reaction all: 56676
    reaction O(g) --> O(s): 42263
    reaction O(g) + O(s) --> CO2(g): 5
    reaction O(g) --> CO(s): 13050
    reaction O(g) --> CO(g): 1336
    reaction O(g) + O(s) --> O(g) + O(g): 22

Particles: 6735 ave 6735 max 6735 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Cells:      8 ave 8 max 8 min
Histogram: 1 0 0 0 0 0 0 0 0 0
GhostCell: 0 ave 0 max 0 min
Histogram: 1 0 0 0 0 0 0 0 0 0
EmptyCell: 0 ave 0 max 0 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Surfs:    12 ave 12 max 12 min
Histogram: 1 0 0 0 0 0 0 0 0 0
GhostSurf: 0 ave 0 max 0 min
Histogram: 1 0 0 0 0 0 0 0 0 0
