#!/bin/bash
#SBATCH --job-name=Atomsim
#SBATCH --partition=qany
#SBATCH --mem=10G
#SBATCH --time=4:00:00
#SBATCH --cpus-per-task=10

# Load modules 
ml load gcc/14.2.0 
ml load openmpi
ml lapack/3.9.1
ml load cmake/3.24.3
ml 

# Move source to node 
cp $SLURM_SUBMIT_DIR/source/* /scratch/$SLURM_JOB_ID/ 
cp $SLURM_SUBMIT_DIR/CMakeLists.txt /scratch/$SLURM_JOB_ID/ 

# Copy binary data from submit directory into work directory
cp $SLURM_SUBMIT_DIR/*.bin /scratch/$SLURM_JOB_ID/  


# Make data folder 
mkdir $SLURM_SUBMIT_DIR/$SLURM_JOB_ID

# Compile using Cmake 
cd /scratch/$SLURM_JOB_ID/
mkdir build 
cd build 
cmake -DCMAKE_BUILD_TYPE=Release ..
cmake --build . 

echo "PROGRAM COMPILED!"

# Run program 
cd ..
mv build/atom1D .

echo "==========Job started at `date` ============"

# ./atom1D sin 0.053 0.057 10 0 250 0.02 5 0.816 3000 150000 0.99
# ./atom1D sin 0.053 0.054755 10 0 10 0.02 5 0.816 3000 150000 0.99
./atom1D sin 0.053 0.054755 5 0 10 0.02 5 0.816 3000 150000 0.99
# ./atom1D sin 0.053 0.057 10 0 1 0.1 10 0.816 100 2000 0.9

echo "==========Job ended at `date` ============"

# Send back data and move out file 
mv /scratch/$SLURM_JOB_ID/all_* $SLURM_SUBMIT_DIR/
mv /scratch/$SLURM_JOB_ID/*.bin $SLURM_SUBMIT_DIR/$SLURM_JOB_ID/
mv /scratch/$SLURM_JOB_ID/*.txt $SLURM_SUBMIT_DIR/$SLURM_JOB_ID/
mv "$SLURM_SUBMIT_DIR/slurm-$SLURM_JOB_ID.out" $SLURM_SUBMIT_DIR/$SLURM_JOB_ID/