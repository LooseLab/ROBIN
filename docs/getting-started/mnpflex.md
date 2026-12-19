# MNP-Flex setup

ROBIN can run **MNP-Flex** inside the combined ROBIN image, via Docker, or submit methylation data to the
**Epignostix API**, then display classification, quality-control, and MGMT
results in the web interface.

## Before you begin

You need:

- A ROBIN workflow that produces the per-sample methylation parquet file.
- The combined ROBIN/MNP-Flex image, a loaded MNP-Flex Docker image, or Epignostix API credentials.
- For the API path: network access from the machine running ROBIN to Epignostix.

For Docker, confirm that running MNP-Flex locally is permitted by your local
information-governance policies. For the API, confirm that sending
sample-derived methylation data to an external service is permitted.

!!! warning "Wait for sufficient sequencing data"

    For the existing end-of-run/manual workflow, MNP-Flex is recommended only after at least **12 hours of sequencing data**
    have been generated for the sample. Running it earlier may provide less
    reliable or less representative results.

## Live classification during sequencing

Add `mnpflex` to the `workflow` list in your workflow TOML, alongside the other
classifiers. For example:

```toml
workflow = "mgmt,cnv,target,fusion,sturgeon,nanodx,mnpflex"
```

Live runs support two execution modes:

- `MNPFLEX_BACKEND=local`: use the bundled `robin-mnpflex` executable in the
  combined ROBIN image (including Singularity/Apptainer).
- `MNPFLEX_BACKEND=docker`: run ROBIN natively and launch the standalone
  MNP-Flex image through the host Docker daemon. Docker must be running.

Both modes use the same scheduling, cumulative input and four-level history.
API runs remain manual; the live workflow never uploads methylation data.
Reinstall this checkout for native ROBIN, or rebuild the combined image/SIF.

For native ROBIN on Apple Silicon with the supplied AMD64 MNP-Flex 1.1.0 image:

```bash
export MNPFLEX_BACKEND=docker
export MNPFLEX_DOCKER_IMAGE=mnpflex:1.1.0
export MNPFLEX_DOCKER_EXTRA_ARGS="--platform linux/amd64"
export MNPFLEX_DOCKER_TECHNOLOGY=nanopore
export MNPFLEX_DOCKER_MODE=standard
export MNPFLEX_DOCKER_THRESHOLD=none
export MNPFLEX_DOCKER_IMPUTE=true
export MNPFLEX_DOCKER_JSON=true
```

Keep `mnpflex` in the workflow TOML. Only MNP-Flex runs under emulation;
ROBIN and Ray run natively. MNP-Flex inference still needs runtime validation
on the target machine.

ROBIN automatically adds bed conversion and schedules MNP-Flex on the
classification queue after methylation updates, without needing the GUI open.
It uses a locked snapshot of the cumulative sample parquet, so sequencing and
bed conversion can continue while classification runs. Updates are batched
like the other classifiers (up to 20 updates, normally 2 seconds idle / 30
seconds busy), with one running and one coalesced pending job per sample.
Manual and workflow runs share an output lock.

This is repeated classification of accumulating data; each native invocation
still loads the MNP-Flex runtime and produces its reports. The actual update
rate depends on runtime and queue load, rather than a guaranteed fixed interval.
Early low-coverage predictions are provisional; enabling live scheduling does
not validate early diagnostic performance.

Latest results use the existing `mnpflex_results_<sample_id>/bundle_summary.json`
and plots, so the MNP-Flex panel and PDF report continue to work. The panel
refreshes every 30 seconds. A `mnpflex_scores.csv` history is written in the
sample folder: timestamps are Unix milliseconds and scores remain decimals
from MNP-Flex. The persistent `mnpflex_history.jsonl` file additionally records
the native subclass, class, family and superfamily labels and scores, classifier
identity, backend, QC and run mode for each successful manual or live classification.

The MNP-Flex panel uses the standard classifier layout for each of its four
levels: a current ranking above a time-series plot, with percentage axes,
a green leading curve and dashed alternatives. The subclass ranking shows the
latest top ten scores. Stored scores remain decimals; only the display is scaled.
History uses classification completion time. Subclass curves include available
calibrated scores for the latest top five entries and historical leaders. At the
other three levels, only the native leading prediction score is available:
other labels are left as gaps, not filled with zero or inferred by summing
subclass scores. Label changes get separate series. Missing/sparse results are
retained without inventing scores. History survives restarts; existing summaries
without a history file still display normally and start tracking on the next run.

`mnpflex_workflow.json` records the latest workflow status. The
old GUI idle-triggered automatic run is suppressed for workflow-managed samples.

A timed-out local run terminates its native process group before releasing the
run lock. Its temporary inputs are removed. A failed inference leaves the
previous successful summary and score history available.

## Choose a backend

Set `MNPFLEX_BACKEND` in the environment of the **server process running
ROBIN**, before starting `robin workflow`:

| Backend | Required settings |
|---------|-------------------|
| `local` | Combined image (or `MNPFLEX_LOCAL_BINARY` pointing to a compatible launcher) |
| `docker` | `MNPFLEX_DOCKER_IMAGE` |
| `api` | `MNPFLEX_USERNAME`, `MNPFLEX_PASSWORD` |
| `disabled` | Hide analysis runs (BED generation remains available) |

If `MNPFLEX_BACKEND` is not set, ROBIN keeps legacy behaviour: API credentials
alone enable the Epignostix backend.

### Bundled local runtime

The combined image defaults to `MNPFLEX_BACKEND=local` and runs MNP-Flex 1.1.0
as an internal process with its own R dependencies. No Docker socket or nested
container is needed. It is designed to use the same path under Singularity or
Apptainer; Linux runtime validation is still required. Build and verification
instructions are in `containers/robin/README.with-mnpflex.md` in the repository.

Local mode uses the existing `MNPFLEX_DOCKER_*` input, timeout and classifier CLI
settings; Docker runtime flags (`MNPFLEX_DOCKER_EXTRA_ARGS`) do not apply.
Override the executable with `MNPFLEX_LOCAL_BINARY` if needed.

### Local Docker

```bash
export MNPFLEX_BACKEND=docker
export MNPFLEX_DOCKER_IMAGE=mnpflex-synnovis:1.0.0

# Load the image once (example Synnovis bundle)
docker load < mnpflex-synnovis-1.0.0.tar.gz
docker images mnpflex-synnovis
```

Use the exact image name and tag shown by `docker images`. Different sites may
use different registry paths or versions, for example
`registry.example.com/mnpflex:2.1.0`.

Optional Docker settings:

| Variable | Default | Purpose |
|----------|---------|---------|
| `MNPFLEX_DOCKER_TIMEOUT` | `3600` | Max seconds per Docker run |
| `MNPFLEX_DOCKER_BINARY` | `docker` | Container CLI (`podman` also works) |
| `MNPFLEX_DOCKER_EXTRA_ARGS` | empty | Extra flags passed to `docker run` |
| `MNPFLEX_DOCKER_INPUT` | `full` | `full` uses `<sample>.mnpflex.bed`; `subset` uses the panel subset BED |

### Epignostix API

```bash
export MNPFLEX_BACKEND=api
export MNPFLEX_USERNAME="your-epignostix-username"
export MNPFLEX_PASSWORD="your-epignostix-password"
```

Optional API settings:

| Variable | Default | Purpose |
|----------|---------|---------|
| `MNPFLEX_BASE_URL` | `https://app.epignostix.com` | Epignostix API base URL |
| `MNPFLEX_WORKFLOW_ID` | `18` | MNP-Flex workflow identifier |
| `MNPFLEX_CLIENT_ID` | `ROBIN` | OAuth client identifier |
| `MNPFLEX_CLIENT_SECRET` | `SECRET` | OAuth client secret |
| `MNPFLEX_SCOPE` | empty | Optional OAuth scope |

!!! note "Legacy variable names"

    Older ROBIN code and release notes may refer to `MNPFLEX_USER` and
    `MNPFLEX_PASS`. Current GUI and batch integration uses
    `MNPFLEX_USERNAME` and `MNPFLEX_PASSWORD`; use the current names for new
    deployments.

Then start ROBIN from the same shell:

```bash
robin workflow <data_folder> \
  --work-dir <output_folder> \
  --reference <reference.fa> \
  --center <center_id>
```

Do not put credentials in the repository, command history, workflow output,
screenshots, or other files that may be shared.

## Confirm that it is enabled

After restarting ROBIN:

1. Open a sample page.
2. Look for the **MNP-Flex results** section and the active backend label.
3. Use **Generate MNP-Flex subset BED** to confirm that the sample methylation
   parquet can be prepared.
4. Once at least **12 hours of sequencing data** have been generated, use
   **Run MNP-Flex analysis**.

The samples overview shows **mnpflex run all** when Docker or API analysis is
configured. ROBIN automatically submits a completed sample when its analysis
jobs have finished, no new data has arrived for **15 minutes**, and no MNP-Flex
result is present (while the sample page is open, or via the bulk action).

Optional:

| Variable | Default | Purpose |
|----------|---------|---------|
| `MNPFLEX_IDLE_SECONDS` | `900` | Seconds without new sample data before automatic MNP-Flex may run |

## Inputs and outputs

ROBIN reconstructs bedMethyl data from the sample parquet, prepares the BED
input required by the selected backend, runs MNP-Flex, and writes a normalized
result bundle for the GUI and reports.

Files are written within the sample output directory:

```text
<sample-id>/
├── <sample-id>.mnpflex.bed
├── <sample-id>.MNPFlex.subset.bed
└── mnpflex_results_<sample-id>/
    ├── bundle_summary.json
    ├── qc_coverage_plot.png
    ├── qc_methylation_density_plot.png
    ├── mgmt_region_plot.png
    └── docker_raw/              # Docker path only: original CSV/PNG outputs
```

## Troubleshooting

**The MNP-Flex section shows a configuration error**

- For Docker: set `MNPFLEX_BACKEND=docker` and `MNPFLEX_DOCKER_IMAGE`.
- For API: set `MNPFLEX_BACKEND=api` with username and password.
- Restart ROBIN after changing its environment.

**The bulk button is missing**

- Confirm Docker or API analysis is configured and valid.
- Restart ROBIN after changing its environment.

**Docker run fails**

- Confirm `docker info` works for the ROBIN process user.
- Confirm `docker image inspect $MNPFLEX_DOCKER_IMAGE` succeeds.
- Review the ROBIN log for `[MNPFlex] Running Docker`.

**Authentication or API upload fails**

- Check the credentials with Epignostix.
- Confirm the machine can reach `MNPFLEX_BASE_URL`.
- Review the ROBIN log for messages containing `MNPFlex`.

**The sample cannot generate a subset BED**

- Confirm the sample output directory contains `<sample-id>.parquet` or
  another sample parquet file.
- Confirm methylation preprocessing completed successfully.

**Results do not appear immediately**

- API processing is asynchronous and can take time.
- Docker runs are synchronous but may take several minutes on large samples.
- Check the ROBIN log for upload, Docker, or adaptation errors.
