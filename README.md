## Dependencies

Snakemake
conda
singularity

All specific deps are handled by the workflow


Some docker container build steps and env creation steps are memory intensive and won't work on amarel's login nodes. Unfortunately, running snakemake instances in interactive jobs leads to very odd and unpredictable behavior.

If you encounter this, instead, run the following in an interactive job before running the workflow as intended on a login node.

```
snakemake singularity_dummies

snakemake --conda-create-envs-only --use-conda
```

## Running on Amarel

```
snakemake --use-conda --use-singularity --use-envmodules --executor slurm --default-resources slurm_partition=genetics_1 --jobs 100 -kpn
```