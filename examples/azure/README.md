# Running D3TaLES workflows on UKY Azure

This example shows how to:

1. Add a `d3tales_wf` workflow to FireWorks using `submit_workflow.py`.
2. Execute one ready Firework on Azure with `rlaunch singleshot` via Slurm.

## Included files

- `submit_singleshot.sbatch`: runs one ready Firework with `rlaunch singleshot`.
- `submit_rapidfire.sbatch`: runs multiple Fireworks serially with `rlaunch rapidfire`.
- `run_worker.sh`: submits `submit_singleshot.sbatch` N times.
- `submit_workflow.py`: adds `d3tales_api.Workflows.wf_writer.d3tales_wf` to LaunchPad.
- `config/FW_config.yaml`: FireWorks config references.
- `config/my_fireworker.yaml`: worker settings, including Gaussian cores/memory.
- `config/my_launchpad.yaml.example`: template for FireWorks LaunchPad credentials.
- `config/db_infos.json`: placeholder for private D3TaLES DB config when using `d3tales_direct`.

## 1) Prepare config files

Create `~/d3workflow` and copy this example there. The examples are configured for LinkBlue account `rdu230`; no account placeholder replacement is required.

- `config/FW_config.yaml`
- `config/my_fireworker.yaml`

Create `config/my_launchpad.yaml` from `config/my_launchpad.yaml.example` and fill in your FireWorks MongoDB values.

```bash
cp examples/azure/config/my_launchpad.yaml.example examples/azure/config/my_launchpad.yaml
chmod 600 examples/azure/config/my_launchpad.yaml
```

## 2) Queue a workflow

`submit_workflow.py` expects a `GausParamSet` JSON file and either `--identifier` or `--smiles`.

```bash
python examples/azure/submit_workflow.py \
  --parameters /path/to/parameter_file.json \
  --identifier 06IGCB \
  --smiles 'CCO' \
  --launchpad-config examples/azure/config/my_launchpad.yaml
```

If `--launchpad-config` is omitted, the script uses `$LP_FILE`, then `~/d3workflow/config/my_launchpad.yaml`.

## 3) Run workers on Azure scratch

Before submitting, push your run folder to Azure scratch (example):

```bash
azsync push ~/d3workflow /lustre2/scratch/$USER
```

Submit one singleshot worker:

```bash
cd /lustre2/scratch/$USER/d3workflow
sbatch submit_singleshot.sbatch
```

Submit many singleshot workers:

```bash
cd /lustre2/scratch/$USER/d3workflow
./run_worker.sh 5
```

Submit one rapidfire worker (default `NLAUNCHES=10`):

```bash
cd /lustre2/scratch/$USER/d3workflow
sbatch submit_rapidfire.sbatch
```

Submit rapidfire with a custom launch count:

```bash
cd /lustre2/scratch/$USER/d3workflow
NLAUNCHES=25 sbatch submit_rapidfire.sbatch
```

Monitor:

```bash
squeue -u $USER
sacct -j <jobid> -X -o JobID,State,ExitCode
```

Pull results back:

```bash
azsync pull /lustre2/scratch/$USER/d3workflow ~
```

## Notes

- The example defaults to the debug queue with `--cpus-per-task=8`.
- Keep `gaussian_nprocshared` and `gaussian_memory` in `my_fireworker.yaml` consistent with the Slurm CPU/memory request.
- `DB_INFO_FILE` is set in worker scripts and points to `config/db_infos.json`; replace it with a private file for `d3tales_direct`.
- Archives are copied by rclone to `uky_seagate:/seagate06-2/cmri235_temp/gemini2-1/cmri235_uksr/d3tales_storage/d3tales_rerun/` during post-processing (configured in `config/my_fireworker.yaml`). The worker account must have a valid `rclone.conf` containing the `uky_seagate` remote.
- For `d3tales_web`, keep upload credentials in a private env file (for example `~/.config/d3tales/upload.env`).
- Do not place PHI, FERPA-protected, export-controlled, or CUI data on this service.

