#!/bin/bash

echo $1
Rscript research/beta-function-simulations/6-1-compile-bootstrap-sims.R -batch $1
