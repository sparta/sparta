SPARTA (27 Aug 2026)
Running on 4 MPI task(s)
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
WARNING: Could not acquire nearby ghost cells b/c grid partition is not clumped (/home/teichmann/sparta/src/grid.cpp:498)
Created 8 child grid cells
  CPU time = 0.00105737 secs
  create/ghost percent = 92.9779 7.02211
balance_grid        rcb cell
Balance grid migrated 4 cells
  CPU time = 0.000358792 secs
  reassign/sort/migrate/ghost percent = 65.677 0.464893 16.667 17.191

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
  CPU time = 0.000892561 secs
  read/check/sort/surf2grid/ghost/inout/particle percent = 16.8591 25.3861 0.297795 49.4459 8.01111 7.60643 0.129067
  surf2grid time = 0.000441335 secs
  map/comm1/comm2/comm3/comm4/split percent = 23.718 17.6218 7.91508 3.37249 22.8038 20.2076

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
      10  0.000240213        0        0        0        0        0 
      20  0.000390797        0        0        0        0        0 
      30  0.000559629        0        0        0        0        0 
      40  0.000738256        0        0        0        0        0 
      50  0.000867088        0        0        0        0        0 
      60  0.000989152        0        0        0        0        0 
      70  0.001135527        0        0        0        0        0 
      80  0.001258251        0        0        0        0        0 
      90  0.001371837        0        0        0        0        0 
     100   0.00326754     6273        0        0        0        0 
     110  0.003987685     6273        0        0        0        0 
     120  0.004581075     6273        0        0        0        0 
     130   0.00534781     6273        0        0        0        0 
     140  0.005875327     6273        0        0        0        0 
     150  0.006579791     6273        0        0        0    49912 
     160  0.008354012     6273        0        0        0    50184 
     170  0.010053229     6273        0        0        0    50184 
     180  0.011597686     6273        0        0        0    50184 
     190  0.014632651      188        0        0     6173    50904 
     200  0.015389036     6471        0        0        0     1024 
     210  0.016138644     6471        0        0        0     1024 
     220  0.016810023     6471        0        0        0     1024 
     230  0.017628141     6471        0        0        0     1024 
     240  0.018336797     6471        0        0        0     1008 
     250  0.019382966     6470        0        0        0    51448 
     260  0.021290132     6469        0        0        0    51608 
     270  0.024046092     6469        0        0        0    51488 
     280  0.025820391     6465        0        0        0    51424 
     290  0.028370017      317        0        0     6236    52048 
     300  0.029082513     6541        0        0        0     1704 
     310  0.029699103     6536        0        0        0     1664 
     320  0.030219263     6531        0        0        0     1624 
     330  0.030651194     6525        0        0        0     1568 
     340   0.03111657     6519        0        0        0     1480 
     350  0.031865972     6518        0        0        0    51352 
     360  0.033447262     6512        0        0        0    51432 
     370  0.036266579     6503        0        0        0    51256 
     380  0.038242347     6491        0        0        0    51128 
     390  0.040494627      415        0        0     6161    51752 
     400  0.041243701     6618        0        0        0     1896 
     410   0.04178068     6605        0        0        0     1840 
     420  0.042314353     6596        0        0        0     1792 
     430  0.042839091     6588        0        0        0     1744 
     440  0.043280547     6573        0        0        0     1648 
     450  0.043906314     6560        0        0        0    51512 
     460  0.045498081     6544        0        0        0    51576 
     470  0.048487513     6537        0        0        0    51400 
     480  0.051400722     6526        0        0        0    51248 
     490   0.05504114      435        0        0     6173    51872 
     500  0.055755281     6717        0        0        0     1976 
     510  0.056214401     6701        0        0        0     1856 
     520  0.056708598     6690        0        0        0     1768 
     530  0.057156552     6678        0        0        0     1688 
     540  0.057704629     6664        0        0        0     1584 
     550  0.058297235     6650        0        0        0    51936 
     560  0.059911822     6640        0        0        0    51952 
     570  0.061545129     6619        0        0        0    51808 
     580  0.063178489     6611        0        0        0    51728 
     590  0.065615829      441        0        0     6247    52344 
     600  0.066522673     6612        0        0        0     1936 
     610  0.067308774     6600        0        0        0     1848 
     620  0.067874009     6578        0        0        0     1744 
     630  0.068516052     6557        0        0        0     1648 
     640  0.069130768     6546        0        0        0     1576 
     650  0.070292727     6531        0        0        0    51032 
     660  0.073613481     6511        0        0        0    51128 
     670  0.076554222     6503        0        0        0    51016 
     680  0.079514896     6496        0        0        0    50856 
     690  0.083451642      439        0        0     6127    51408 
     700  0.084369627     6731        0        0        0     1808 
     710  0.085033084     6711        0        0        0     1720 
     720   0.08576079     6698        0        0        0     1640 
     730  0.086248653     6687        0        0        0     1568 
     740  0.086723341     6673        0        0        0     1496 
     750  0.087350065     6657        0        0        0    52064 
     760  0.089177526     6645        0        0        0    52128 
     770  0.090951392     6636        0        0        0    52024 
     780  0.092628358     6620        0        0        0    51912 
     790  0.095036012      445        0        0     6262    52560 
     800  0.095738966     6694        0        0        0     2048 
     810  0.096221779     6680        0        0        0     1960 
     820  0.096651397     6664        0        0        0     1920 
     830  0.097086557     6656        0        0        0     1848 
     840  0.097695244     6645        0        0        0     1680 
     850  0.098729083     6631        0        0        0    51776 
     860   0.10189911     6622        0        0        0    51904 
     870   0.10505291     6607        0        0        0    51728 
     880   0.10806438     6599        0        0        0    51584 
     890   0.11186625      494        0        0     6214    52384 
     900   0.11278331     6683        0        0        0     2088 
     910   0.11354494     6667        0        0        0     2024 
     920   0.11442664     6655        0        0        0     1872 
     930   0.11509653     6639        0        0        0     1800 
     940   0.11577318     6629        0        0        0     1736 
     950   0.11670303     6618        0        0        0    51456 
     960   0.11975226     6603        0        0        0    51560 
     970   0.12289384     6586        0        0        0    51480 
     980   0.12591364     6570        0        0        0    51336 
     990   0.13014641      499        0        0     6164    52016 
    1000   0.13124142     6772        0        0        0     2144 
Loop time of 0.131278 on 4 procs for 1000 steps with 6772 particles
Performance: 7617.446 timesteps/s, 51.585 Mparticle-step/s

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Move    | 0.0019471  | 0.046185   | 0.098804   |  20.7 | 35.18
Coll    | 0          | 0          | 0          |   0.0 |  0.00
Sort    | 0          | 0          | 0          |   0.0 |  0.00
Comm    | 0.0057006  | 0.0060909  | 0.006507   |   0.5 |  4.64
Modify  | 0.00012072 | 0.0031064  | 0.0061271  |   5.3 |  2.37
Output  | 0.0016936  | 0.0022853  | 0.0040559  |   2.1 |  1.74
MPI Sync| 0.011055   | 0.066447   | 0.11462    |  18.8 | 50.62
Other   |            | 0.007164   |            |       |  5.46

Particle moves    = 5381366 (5.38M)
Cells touched     = 5458660 (5.46M)
Particle comms    = 687 (0.687K)
Boundary collides = 0 (0K)
Boundary exits    = 879 (0.879K)
SurfColl checks   = 19782840 (19.8M)
SurfColl occurs   = 56667 (56.7K)
Surf reactions    = 56667 (56.7K)
Collide attempts  = 0 (0K)
Collide occurs    = 0 (0K)
Reactions         = 0 (0K)
Particles stuck   = 0
Axisymm bad moves = 0

Particle-moves/CPUsec/proc: 1.02481e+07
Particle-moves/step: 5381.37
Cell-touches/particle/step: 1.01436
Particle comm iterations/step: 1.43
Particle fraction communicated: 0.000127663
Particle fraction colliding with boundary: 0
Particle fraction exiting boundary: 0.000163341
Surface-checks/particle/step: 3.67617
Surface-collisions/particle/step: 0.0105302
Surf-reactions/particle/step: 0.0105302
Collision-attempts/particle/step: 0
Collisions/particle/step: 0
Reactions/particle/step: 0

Surface reaction tallies:
  id adsorb_test_gs2 style adsorb #-of-reactions 9
    reaction all: 56667
    reaction O(g) --> O(s): 42366
    reaction O(g) + O(s) --> CO2(g): 6
    reaction O(g) --> CO(s): 13006
    reaction O(g) --> CO(g): 1267
    reaction O(g) + O(s) --> O(g) + O(g): 22

Particles: 1693 ave 3341 max 60 min
Histogram: 2 0 0 0 0 0 0 0 0 2
Cells:      2 ave 2 max 2 min
Histogram: 4 0 0 0 0 0 0 0 0 0
GhostCell: 6 ave 6 max 6 min
Histogram: 4 0 0 0 0 0 0 0 0 0
EmptyCell: 6 ave 6 max 6 min
Histogram: 4 0 0 0 0 0 0 0 0 0
Surfs:    12 ave 12 max 12 min
Histogram: 4 0 0 0 0 0 0 0 0 0
GhostSurf: 0 ave 0 max 0 min
Histogram: 4 0 0 0 0 0 0 0 0 0
