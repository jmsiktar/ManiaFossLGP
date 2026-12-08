# ManiaFossLGP
This repository gives MATLAB code for enhanced (cutoff) FEMs for overcoming Lavrentiev Gap Phenomenon (LGP) in Manià and Foss's problems. The idea is to overcome the Lavrentiev Gap Phenomenon in calculus of variations problems by pointwise truncation of the gradient, essentially curbing singularities that may arise as the mesh size in the problem goes to zero.

This repository has two main folders:

1. "Mania" folder (1D problem): gives the minimization routine for Mania's functional with a cutoff (optscriptFEMsplit.m); for comparison a file that showcases the appearance of the LGP without a cutoff applied is also included (optscripttrue.m)
2. "Foss" folder (2D problem): gives the minimization routine for Foss's functional with a cutoff (ostscript.m); there is a user parameter cutoff, which, if set equal to false, removes the cutoff and demonstrates the LGP appearing

NOTE: all other files are helper functions for the main optimization routines

The files in this repository generate the numerical tables in the paper: https://arxiv.org/pdf/2410.06434
