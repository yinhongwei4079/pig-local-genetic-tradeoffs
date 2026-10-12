#!/usr/bin/env bash
set -euo pipefail

# Repository and analysis locations
export CODE_ROOT="/path/to/pig-local-genetic-tradeoffs"
export ANALYSIS_ROOT="/path/to/PigTradeoff_Project1/analysis"
export PUBLIC_DATA_ROOT="/path/to/public_data"
export PRIVATE_DATA_ROOT="/path/to/provider_supplied_data"

# External executables
export PLINK2="plink2"
export PLINK19="plink"
export GCTA="gcta64"
export R_SCRIPT="Rscript"
export PYTHON="python"
export BEAGLE_JAR="/path/to/beagle.jar"

# Scheduler defaults may be overridden when submitting jobs.
export P1_THREADS="${P1_THREADS:-40}"

