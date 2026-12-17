# NASA path on one rented Vultr CPU VM

`.github/workflows/vultr.yml` with `ACTION=nasa` in `vultr.conf` rents ONE Vultr CPU VM, runs NASA's own
TPS there (the "NASA path", CPU only, exactly as `.github/workflows/oracle.yml` does it), brings the results
back as the Actions artifact `vultr-nasa-results` and always destroys the VM. Purpose: compare the GPU
rewrite star by star with NASA's code on more stars than the 20 of `nasa_test20`.

## How to run

1. In `vultr.conf` set `ACTION=nasa` (the committed default is `ACTION=list`, the free read-only listing),
   and check `LIST`, `STAGE`, `PLAN`, `RUN_MIN`, `MAX_USD`. For the 150-star comparison:

   ```
   ACTION=nasa
   PLAN=voc-g-32c-128gb-640s-amd
   LIST=data/lists/nasa_cmp150.txt
   STAGE=nasacmp1
   RUN_MIN=270
   MAX_USD=8
   OCT_TIMEOUT=9000
   KR_INVERT=0
   ```
2. Push that commit to branch `vultr-run`. **This spends money.**
3. The job log shows the plan, price, region and the cost ceiling, then one progress line a minute
   (phase, stars done, ok/partial/fail counts, load). At the end it prints the same summary as oracle.yml
   (status counts, wall time, `nasatce` lines, stars/day) and how many stars did not finish.
4. Results: artifact `vultr-nasa-results`, layout `<STAGE>/stars/<KIC>.txt` (as oracle-results), plus
   `<STAGE>/fail/*.log`, `<STAGE>/vultr_run.txt` (machine, commit, parallel jobs, wall time) and
   `<STAGE>/vultr_vm.log`. Copy it to branch `collected` with collect.yml (`PATTERN=vultr-nasa-results`).

## What the job does

`scripts/vultr_nasa.sh` (on the GitHub runner) and `scripts/vultr_nasa_vm.sh` (on the VM):

- **settings**: reads `vultr.conf`, looks up the plan's hourly price and refuses to start if
  `price * (RUN_MIN + 30) / 60 > MAX_USD`. Picks the Ubuntu 24.04 x64 image and the first region that has
  the plan available now (`REGION` overrides; US east first, the light curves come from S3 us-east-1).
- **cleanup**: destroys any instance tagged `kr-auto` with a `kr-nasa-*` label from an earlier run, and
  their ssh keys, and says what it destroyed. Only one `nasa` job runs at a time (concurrency group).
- **create**: fresh ed25519 key made in the job, registered with Vultr, instance `kr-nasa-<run>-<attempt>`
  tagged `kr-auto`; waits until it is active and ssh answers.
- **start**: copies `vultr_nasa_vm.sh` over and starts it detached (`setsid nohup`), so an ssh drop does not
  stop the search. On the VM: Octave 8.4 + statistics from apt (stops if Octave is not 8.x), clone of this
  public repo at the exact commit, `get_nasa_code.sh`, `make mex-cpu`, then `nasa_star.sh` per star with
  `xargs -P` (vCPUs - 2, capped at 3 GB RAM per star; 30 on the default plan), one thread per star,
  `KR_FAST_TPS=1`, all inside `timeout RUN_MIN`.
- **poll** every 60 s, **fetch** the out directory over ssh, **upload** the artifact.
- **destroy** (`if: always()`): destroys the instance (by id and by label), deletes the key, then lists the
  instances and fails loudly if any `kr-auto` instance is left.

The API key is only given to the steps that call the Vultr API, goes to curl on stdin, and never reaches the
VM. The job limit is 350 min; the search on the VM always ends by job start + RUN_MIN + 30 min.

## Cost and time

Default plan `voc-g-32c-128gb-640s-amd`: 32 vCPU, 128 GB, about $1.315/h. A run costs about
(setup ~15 min + search + ~5 min) x $1.315/h, at most ~$7 with `RUN_MIN=270`. The account credit is $260.

NASA-path time per star was 167-5,489 s on Vast CPUs and ~4,000 s on the Oracle ARM VM (20 at a time).
With 30 at a time, 150 stars take about 5 x the mean star time: ~3.5 h at a 2,500 s mean, ~5.5 h at
4,000 s. So expect most of the 150 within 290 min and maybe some cut off; stars that did not finish have no
`stars/<KIC>.txt` (the summary counts them). To finish them, put the missing KICs in a new list and run again
with a new STAGE.

## If something goes wrong

- A VM that survives a crash of the runner keeps costing $1.3/h (Vultr also bills stopped VMs). The next
  `ACTION=nasa` run destroys it in its cleanup step; `ACTION=list` shows it (tags column). Otherwise destroy
  it in the Vultr console.
- New Vultr accounts can have limits on instance size or monthly spend; the create step then fails with
  Vultr's error message and the destroy step still runs.

## Review fixes (2026-12-15, MAI-2 review of the vultr-nasa branch)
- Backstop: `.github/workflows/vultr-reaper.yml` (runs from the default branch every 30 min) destroys instances
  labelled kr-nasa-* / kr-gpuprobe-* older than 6 h (no job lives past 350 min) and kr-nasa-* ssh keys as old.
- POSTs are not retried on a lost answer or 5xx (only on 429); a lost create answer is resolved by looking the
  instance or key up by its unique label, never by posting again.
- Only an HTTP 404 proves an instance gone; leftover cleanup that cannot list or destroy stops the run before
  a new VM is created.
- Time budget: RUN_MIN at most 270; destroy runs right after fetch, before the artifact upload, with short API
  calls. Worst case: 30 + 270 + 4 + 10 + 15 = 329 of 350 min.
- A VM that stops for any reason other than a finished or time-limited search fails the job; so does a fetch
  with no results. The price must be a positive number, and the estimate covers RUN_MIN + 60 min.
- The API key is not exported to child processes; the read-only listing sends it on curl's stdin.
