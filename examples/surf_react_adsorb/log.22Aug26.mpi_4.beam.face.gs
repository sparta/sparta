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

boundary	    	oo oo so


create_box          -11 11 -11 11 0 10
Created orthogonal box = (-11 -11 0) to (11 11 10)
create_grid 	    2 2 2
WARNING: Could not acquire nearby ghost cells b/c grid partition is not clumped (/home/teichmann/sparta/src/grid.cpp:498)
Created 8 child grid cells
  CPU time = 0.000844143 secs
  create/ghost percent = 93.215 6.78499
balance_grid        rcb cell
Balance grid migrated 4 cells
  CPU time = 0.000455039 secs
  reassign/sort/migrate/ghost percent = 75.7104 0.318874 9.56797 14.4027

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
      10   7.1064e-05        0        0        0        0        0 
      20  0.000150656        0        0        0        0        0 
      30  0.000215724        0        0        0        0        0 
      40  0.000272829        0        0        0        0        0 
      50   0.00034395        0        0        0        0        0 
      60  0.000418015        0        0        0        0        0 
      70  0.000514214        0        0        0        0        0 
      80  0.000585799        0        0        0        0        0 
      90  0.000660159        0        0        0        0        0 
     100  0.001772989     3160        0        0        0        0 
     110  0.001937429     3160        0        0        0        0 
     120  0.002098445     3160        0        0        0        0 
     130  0.002259781     3160        0        0        0        0 
     140  0.002425035     3160        0        0        0        0 
     150  0.002624802     3160        0        0        0        0 
     160   0.00279982     3160        0        0        0        0 
     170  0.002962649     3160        0        0        0        0 
     180  0.003176668     3160        0        0        0        0 
     190  0.004182193     3160        0        0        0        0 
     200  0.004915338     3228        0        0        0        0 
     210  0.005115538     3199        0        0        0        0 
     220  0.005299872     3199        0        0        0        0 
     230  0.005521071     3199        0        0        0        0 
     240  0.005707352     3199        0        0        0        0 
     250  0.005892598     3199        0        0        0        0 
     260  0.006055477     3199        0        0        0        0 
     270   0.00626818     3199        0        0        0        0 
     280  0.006465721     3199        0        0        0        0 
     290  0.006624167     3199        0        0        0        0 
     300  0.007458033     3270        0        0        0        0 
     310  0.007766279     3242        0        0        0        0 
     320  0.008024608     3241        0        0        0        0 
     330  0.008249607     3237        0        0        0        0 
     340   0.00851668     3237        0        0        0        0 
     350  0.008759387     3235        0        0        0        0 
     360  0.008998504     3233        0        0        0        0 
     370  0.009223274     3230        0        0        0        0 
     380  0.009411384     3227        0        0        0        0 
     390  0.009738439     3222        0        0        0        0 
     400  0.010656442     3372        0        0        0        0 
     410  0.010975505     3327        0        0        0        0 
     420  0.011356868     3324        0        0        0        0 
     430  0.011606382     3321        0        0        0        0 
     440  0.011809233     3318        0        0        0        0 
     450  0.012020022     3314        0        0        0        0 
     460  0.012202849     3306        0        0        0        0 
     470  0.012397551     3302        0        0        0        0 
     480  0.012570822     3300        0        0        0        0 
     490  0.012747464     3296        0        0        0        0 
     500   0.01350728     3405        0        0        0        0 
     510  0.013723258     3378        0        0        0        0 
     520  0.013957778     3371        0        0        0        0 
     530  0.014164943     3361        0        0        0        0 
     540  0.014347191     3352        0        0        0        0 
     550  0.014590263     3348        0        0        0        0 
     560  0.014781194     3338        0        0        0        0 
     570  0.014983295     3329        0        0        0        0 
     580  0.015264139     3325        0        0        0        0 
     590  0.015448819     3319        0        0        0        0 
     600  0.016494232     3418        0        0        0        0 
     610  0.016725915     3392        0        0        0        0 
     620  0.016975027     3386        0        0        0        0 
     630  0.017187022     3381        0        0        0        0 
     640  0.017377134     3377        0        0        0        0 
     650  0.017587986     3366        0        0        0        0 
     660  0.017806157     3358        0        0        0        0 
     670  0.018014534     3352        0        0        0        0 
     680  0.018208137     3345        0        0        0        0 
     690  0.018388432     3337        0        0        0        0 
     700  0.019055926     3386        0        0        0        0 
     710  0.019388941     3338        0        0        0        0 
     720  0.019589528     3329        0        0        0        0 
     730  0.019792196     3323        0        0        0        0 
     740  0.019966937     3316        0        0        0        0 
     750  0.020176553     3308        0        0        0        0 
     760  0.020345516     3297        0        0        0        0 
     770   0.02051952     3289        0        0        0        0 
     780  0.020709637     3286        0        0        0        0 
     790  0.020907895     3278        0        0        0        0 
     800  0.021571913     3353        0        0        0        0 
     810  0.021779904     3315        0        0        0        0 
     820  0.021985043     3311        0        0        0        0 
     830   0.02219584     3305        0        0        0        0 
     840  0.022383426     3300        0        0        0        0 
     850  0.022592906     3297        0        0        0        0 
     860  0.022764851     3291        0        0        0        0 
     870  0.022958187     3284        0        0        0        0 
     880  0.023238036     3276        0        0        0        0 
     890  0.023429557     3271        0        0        0        0 
     900  0.024239061     3387        0        0        0        0 
     910  0.024435252     3348        0        0        0        0 
     920  0.024645675     3340        0        0        0        0 
     930  0.024837441     3335        0        0        0        0 
     940  0.025096835     3327        0        0        0        0 
     950  0.025285412     3322        0        0        0        0 
     960  0.025475724     3318        0        0        0        0 
     970  0.025666834     3313        0        0        0        0 
     980  0.025839755     3304        0        0        0        0 
     990  0.026038342     3297        0        0        0        0 
    1000  0.026750572     3386        0        0        0        0 
Loop time of 0.0267834 on 4 procs for 1000 steps with 3386 particles
Performance: 37336.592 timesteps/s, 126.422 Mparticle-step/s

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Move    | 0.0019825  | 0.0064191  | 0.010982   |   5.5 | 23.97
Coll    | 0          | 0          | 0          |   0.0 |  0.00
Sort    | 0          | 0          | 0          |   0.0 |  0.00
Comm    | 0.0049691  | 0.005148   | 0.0053418  |   0.2 | 19.22
Modify  | 7.915e-05  | 0.0016484  | 0.0033347  |   3.9 |  6.15
Output  | 0.00083343 | 0.0012356  | 0.0024365  |   2.0 |  4.61
MPI Sync| 0.0028881  | 0.0099594  | 0.016501   |   6.5 | 37.18
Other   |            | 0.002373   |            |       |  8.86

Particle moves    = 2958494 (2.96M)
Cells touched     = 3028986 (3.03M)
Particle comms    = 14622 (14.6K)
Boundary collides = 634 (0.634K)
Boundary exits    = 401 (0.401K)
SurfColl checks   = 0 (0K)
SurfColl occurs   = 0 (0K)
Surf reactions    = 28234 (28.2K)
Collide attempts  = 0 (0K)
Collide occurs    = 0 (0K)
Reactions         = 0 (0K)
Particles stuck   = 0
Axisymm bad moves = 0

Particle-moves/CPUsec/proc: 2.7615e+07
Particle-moves/step: 2958.49
Cell-touches/particle/step: 1.02383
Particle comm iterations/step: 1.412
Particle fraction communicated: 0.00494238
Particle fraction colliding with boundary: 0.000214298
Particle fraction exiting boundary: 0.000135542
Surface-checks/particle/step: 0
Surface-collisions/particle/step: 0
Surf-reactions/particle/step: 0.00954337
Collision-attempts/particle/step: 0
Collisions/particle/step: 0
Reactions/particle/step: 0

Surface reaction tallies:
  id adsorb_test_gs2 style adsorb #-of-reactions 9
    reaction all: 28234
    reaction O(g) --> O(s): 21139
    reaction O(g) + O(s) --> CO2(g): 3
    reaction O(g) --> CO(s): 6461
    reaction O(g) --> CO(g): 623
    reaction O(g) + O(s) --> O(g) + O(g): 8

Particles: 846.5 ave 1643 max 53 min
Histogram: 2 0 0 0 0 0 0 0 0 2
Cells:      2 ave 2 max 2 min
Histogram: 4 0 0 0 0 0 0 0 0 0
GhostCell: 6 ave 6 max 6 min
Histogram: 4 0 0 0 0 0 0 0 0 0
EmptyCell: 6 ave 6 max 6 min
Histogram: 4 0 0 0 0 0 0 0 0 0
