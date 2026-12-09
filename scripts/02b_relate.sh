#!/usr/bin/env bash
# OPTIONAL second ARG method: Relate (Speidel et al. 2019). Binaries: https://myersgroup.github.io/relate/  -> export RELATE=/path/to/relate
# Status: SKETCH, not tested here (binary was not downloadable from the sandbox). Check against Relate docs before use.
# Steps per scenario: sim+ref npz -> haps/sample files -> RelateFileFormats/Relate --mode All -> convert to tskit (RelateFileFormats --mode ConvertToTreeSequence)
# -> then reuse the GNN code in 02_arg_lai.py (factor out `gnn_calls(ts, ref_sets, adm)`; sample order: ref then admixed).
# Relate needs: --haps, --sample, --map (HapMap-like: pos COMBINED_rate Genetic_Map), --mutation_rate 1.25e-8, -N 30000 (Ne*2), --ancestor (optional polarisation).
echo "Not implemented yet - see header"; exit 1
