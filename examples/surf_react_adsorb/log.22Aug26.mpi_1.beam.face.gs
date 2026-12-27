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

boundary	    	oo oo so


create_box          -11 11 -11 11 0 10
Created orthogonal box = (-11 -11 0) to (11 11 10)
create_grid 	    2 2 2
Created 8 child grid cells
  CPU time = 0.000737259 secs
  create/ghost percent = 96.7044 3.29559
balance_grid        rcb cell
Balance grid migrated 0 cells
  CPU time = 8.8879e-05 secs
  reassign/sort/migrate/ghost percent = 76.3937 0.453425 17.7387 5.4141

global		    	nrho 1e10 fnum 1e6

species		    	air.species O CO CO2 O2 C
mixture		    	air O O2 vstream 0 1000 -1000

mixture             air O   frac 1.0
mixture             air CO  frac 0.0
mixture             air CO2 frac 0.0
mixture             air C   frac 0.0
mixture 			air O2 frac 0.0


surf_collide        1 cll 300.0 0.5 0.5 0.5 0.5

bound_modify 		zlo collide 1

##################################### SURF REACT ADSORB ######################################
##################################### FACE/BOUNDARY OPTION ###################################

#surf_react        	adsorb_test_gs1 adsorb gs sample-GS_1.surf nsync 1 face 1000 6.022e18 O CO
#bound_modify        zlo react adsorb_test_gs1


surf_react        	adsorb_test_gs2 adsorb gs sample-GS_2.surf nsync 1 face 1000 6.022e18 O CO
bound_modify        zlo react adsorb_test_gs2

########################## BEAM ############################################################
# Beam at multiple points so that different processors handle the surface collisions

region              circle1 cylinder z  0 -10 1 INF INF

fix                 in1 emit/face/file air zhi data.beam beam_area_1 nevery 100 region circle1 twopass

################################################################################################

#dump                2 image all 10 image.*.ppm type type pdiam 0.2 surf proc 0.01 size 512 512 zoom 1.75 gline no 0.005
#dump_modify	     2 pad 4

timestep            0.0001

stats		    	10
stats_style	    	step cpu np nattempt ncoll nscoll nscheck
run 		    	1000
Memory usage per proc in Mbytes:
  particles (ave,min,max) = 0 0 0
  grid      (ave,min,max) = 1.51379 1.51379 1.51379
  surf      (ave,min,max) = 0 0 0
  modify    (ave,min,max) = 0 0 0
  total     (ave,min,max) = 1.51379 1.51379 1.51379
Step CPU Np Natt Ncoll Nscoll Nscheck 
       0            0        0        0        0        0        0 
      10    7.563e-06        0        0        0        0        0 
      20   1.3481e-05        0        0        0        0        0 
      30   1.8814e-05        0        0        0        0        0 
      40   2.3988e-05        0        0        0        0        0 
      50   2.9343e-05        0        0        0        0        0 
      60   4.6966e-05        0        0        0        0        0 
      70   5.2654e-05        0        0        0        0        0 
      80   5.8364e-05        0        0        0        0        0 
      90   6.4054e-05        0        0        0        0        0 
     100  0.001197036     3130        0        0        0        0 
     110  0.001393226     3130        0        0        0        0 
     120  0.001591283     3130        0        0        0        0 
     130  0.001787631     3130        0        0        0        0 
     140  0.001980126     3130        0        0        0        0 
     150  0.002242072     3130        0        0        0        0 
     160   0.00245984     3130        0        0        0        0 
     170  0.002653892     3130        0        0        0        0 
     180  0.002846555     3130        0        0        0        0 
     190  0.003040995     3130        0        0        0        0 
     200  0.004194425     3177        0        0        0        0 
     210  0.004405227     3152        0        0        0        0 
     220  0.004611469     3152        0        0        0        0 
     230  0.004815285     3152        0        0        0        0 
     240  0.005020197     3152        0        0        0        0 
     250  0.005248318     3152        0        0        0        0 
     260  0.005453015     3152        0        0        0        0 
     270  0.005657931     3152        0        0        0        0 
     280  0.005862777     3152        0        0        0        0 
     290  0.006067052     3152        0        0        0        0 
     300   0.00721003     3327        0        0        0        0 
     310  0.007420146     3293        0        0        0        0 
     320  0.007631495     3292        0        0        0        0 
     330  0.007845788     3291        0        0        0        0 
     340  0.008059162     3291        0        0        0        0 
     350  0.008326507     3290        0        0        0        0 
     360  0.008539628     3287        0        0        0        0 
     370  0.008752986     3285        0        0        0        0 
     380  0.008966022     3284        0        0        0        0 
     390   0.00919451     3279        0        0        0        0 
     400  0.010489881     3350        0        0        0        0 
     410  0.010712675     3326        0        0        0        0 
     420  0.010928854     3324        0        0        0        0 
     430  0.011144287     3322        0        0        0        0 
     440  0.011360026     3318        0        0        0        0 
     450  0.011600127     3315        0        0        0        0 
     460  0.011815135     3308        0        0        0        0 
     470   0.01203149     3299        0        0        0        0 
     480  0.012256297     3297        0        0        0        0 
     490  0.012471188     3295        0        0        0        0 
     500  0.013592124     3436        0        0        0        0 
     510  0.013838411     3397        0        0        0        0 
     520  0.014059673     3391        0        0        0        0 
     530  0.014342845     3381        0        0        0        0 
     540  0.014563176     3373        0        0        0        0 
     550  0.014797771     3371        0        0        0        0 
     560  0.015005137     3366        0        0        0        0 
     570  0.015258376     3353        0        0        0        0 
     580  0.015478601     3345        0        0        0        0 
     590  0.015715586     3335        0        0        0        0 
     600   0.01693056     3379        0        0        0        0 
     610  0.017137712     3356        0        0        0        0 
     620  0.017398736     3350        0        0        0        0 
     630  0.017605325     3340        0        0        0        0 
     640  0.017842728     3335        0        0        0        0 
     650  0.018079004     3329        0        0        0        0 
     660  0.018391969     3314        0        0        0        0 
     670   0.01860908     3307        0        0        0        0 
     680  0.018874978     3297        0        0        0        0 
     690  0.019118397     3291        0        0        0        0 
     700  0.020334295     3421        0        0        0        0 
     710   0.02058639     3373        0        0        0        0 
     720  0.020810242     3368        0        0        0        0 
     730  0.021031764     3358        0        0        0        0 
     740  0.021250854     3351        0        0        0        0 
     750  0.021495479     3345        0        0        0        0 
     760    0.0217158     3335        0        0        0        0 
     770  0.021935542     3330        0        0        0        0 
     780   0.02223851     3320        0        0        0        0 
     790  0.022497926     3314        0        0        0        0 
     800  0.023649981     3442        0        0        0        0 
     810  0.023873993     3403        0        0        0        0 
     820   0.02409634     3398        0        0        0        0 
     830  0.024320593     3389        0        0        0        0 
     840  0.024552739     3382        0        0        0        0 
     850  0.024797553     3375        0        0        0        0 
     860   0.02501815     3363        0        0        0        0 
     870  0.025236703     3355        0        0        0        0 
     880  0.025454923     3352        0        0        0        0 
     890  0.025674802     3348        0        0        0        0 
     900  0.026903348     3466        0        0        0        0 
     910  0.027114763     3427        0        0        0        0 
     920  0.027315689     3423        0        0        0        0 
     930  0.027524956     3414        0        0        0        0 
     940  0.027751861     3406        0        0        0        0 
     950  0.027994995     3400        0        0        0        0 
     960  0.028218663     3394        0        0        0        0 
     970  0.028435536     3387        0        0        0        0 
     980  0.028671562     3382        0        0        0        0 
     990   0.02888449     3373        0        0        0        0 
    1000  0.030000681     3456        0        0        0        0 
Loop time of 0.0300163 on 1 procs for 1000 steps with 3456 particles
Performance: 33315.248 timesteps/s, 115.137 Mparticle-step/s

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Move    | 0.022365   | 0.022365   | 0.022365   |   0.0 | 74.51
Coll    | 0          | 0          | 0          |   0.0 |  0.00
Sort    | 0          | 0          | 0          |   0.0 |  0.00
Comm    | 0.0004197  | 0.0004197  | 0.0004197  |   0.0 |  1.40
Modify  | 0.0049235  | 0.0049235  | 0.0049235  |   0.0 | 16.40
Output  | 0.0018836  | 0.0018836  | 0.0018836  |   0.0 |  6.28
MPI Sync| 0.00012436 | 0.00012436 | 0.00012436 |   0.0 |  0.41
Other   |            | 0.0003     |            |       |  1.00

Particle moves    = 3000853 (3M)
Cells touched     = 3044268 (3.04M)
Particle comms    = 0 (0K)
Boundary collides = 688 (0.688K)
Boundary exits    = 420 (0.42K)
SurfColl checks   = 0 (0K)
SurfColl occurs   = 0 (0K)
Surf reactions    = 28245 (28.2K)
Collide attempts  = 0 (0K)
Collide occurs    = 0 (0K)
Reactions         = 0 (0K)
Particles stuck   = 0
Axisymm bad moves = 0

Particle-moves/CPUsec/proc: 9.99742e+07
Particle-moves/step: 3000.85
Cell-touches/particle/step: 1.01447
Particle comm iterations/step: 1
Particle fraction communicated: 0
Particle fraction colliding with boundary: 0.000229268
Particle fraction exiting boundary: 0.00013996
Surface-checks/particle/step: 0
Surface-collisions/particle/step: 0
Surf-reactions/particle/step: 0.00941232
Collision-attempts/particle/step: 0
Collisions/particle/step: 0
Reactions/particle/step: 0

Surface reaction tallies:
  id adsorb_test_gs2 style adsorb #-of-reactions 9
    reaction all: 28245
    reaction O(g) --> O(s): 21100
    reaction O(g) + O(s) --> CO2(g): 2
    reaction O(g) --> CO(s): 6457
    reaction O(g) --> CO(g): 682
    reaction O(g) + O(s) --> O(g) + O(g): 4

Particles: 3456 ave 3456 max 3456 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Cells:      8 ave 8 max 8 min
Histogram: 1 0 0 0 0 0 0 0 0 0
GhostCell: 0 ave 0 max 0 min
Histogram: 1 0 0 0 0 0 0 0 0 0
EmptyCell: 0 ave 0 max 0 min
Histogram: 1 0 0 0 0 0 0 0 0 0
