#!/bin/bash
#SBATCH --job-name=finalProject       
#SBATCH --account=class            # generally, set to either class, project, or your PIs last name
#SBATCH --partition=class          # can use cas if that partition is available to you
#SBATCH --mail-user=summer.duba@wsu.edu       
#SBATCH --mail-type=END,FAIL       # options include BEGIN,END,FAIL many people remove END to reduce emails
#SBATCH --nodes=1
#SBATCH --ntasks-per-node=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=10G
#SBATCH --time=1-0:00:00     
#SBATCH --output=%x.o%j            # standard output file formatted: [jobname].o[jobid]
#SBATCH --error=%x.e%j             # error output file formatted: [jobname].e[jobid]

#USAGE: sbatch finalProject.slurm

#check module avail r
module load r

Rscript --vanilla compToolProjv2.r






