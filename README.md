## Dependencies


Most deps are installed via pixi.

See lockfile for version details.

Important stuff (infrastructural, for actually running the workflow) are as follows: 

- pixi v0.59.0 (deps below are managed via pixi)
- snakemake
- snakemake-executor-plugin-slurm (if running on slurm system)

Some other dependencies must be installed outside of pixi.

- apptainer/singularity


## pixi setup

```
# first time developing the project
pixi init
pixi project channel add conda-forge
pixi project channel add bioconda
pixi config set --local run-post-link-scripts insecure
pixi add <pkgs>

# subsequent use
pixi install
pixi shell
```


## run

Dfam must be downloaded and configured for recent EarlGrey versions. First run only the rule earlgrey_setup to configure per Earlgrey installation instructions.

```
snakemake earlgrey_setup --executor slurm --default-resources slurm_partition=main --jobs 100 --latency-wait 12 -kpn
```

Then run configure_dfam40.sh, which should have appeared in the working directory.

```
pixi shell -e repeatmask
bash configure_dfam40.sh

# prompt 1: enter 1,2,3 (root, curated consensus, curated profile hmm)
# prompt 2: enter 0,4 (root, diptera)
```

Then check `ls .pixi/envs/repeatmask/share/famdb-3.0.0/Libraries/famdb/` to confirm the libraries have appeared.

```
ln -s $(realpath .pixi/envs/repeatmask/share/famdb-3.0.0/Libraries/famdb) .pixi/envs/repeatmask/share/RepeatMasker/Libraries/
```

After that setup is complete, the actual run can begin. This includes a test run of earlgrey.

```
pixi shell

snakemake step1 --executor slurm --default-resources slurm_partition=main --jobs 100 --latency-wait 12 -kpn
```

After that is complete and all earlgrey results have been inspected to ensure no cryptic errors occurred during earlgrey's run, follow with:

```
pixi shell

snakemake --executor slurm --default-resources slurm_partition=main --jobs 100 --latency-wait 12 -kpn
```