TOM COLLINSON 21/10/2025

***
This is a series of programs intented to implement numerical linear algebra methods to
efficiently evolve a system of 2D Gray-Scott equations. The programs are implemented
in Fortran95 allowing for efficient memory referencing and access. We also implement
parallel processing, which is made further efficient by passing vectors between
processess whilst computing local data.

The programs were made for a final year coursework in Scientific Computing
***
HOW TO RUN:

To compile the grayscott.f90 program in either of the directories /parallel_grayscott/ or /parallel_efficient_grayscott/, enter the directory
and run the command "make clean" followed by "make", which will compile an executable grayscott which can be run with the command
"sbatch jobscript.slm"

To change the input parameters for either program, edit the file input.dat
To change the numer of processes the program is run on, edit the jobscript.slm file
***

