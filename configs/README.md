# Experiment configuration format

`t1_start_compressors.py` accepts a JSON file whose top level is an object with a nonempty task list `tasks`, which stays a list even with a single task. An experiment submitted as a Slurm job also gives its resources under `slurm`, and `install_dir` chooses another install directory:

```json
{
  "install_dir":"install_final18_rd",
  "slurm":{"partition":"shared","cpus":8,"time":"00:10:00"},
  "tasks":[...]
}
```

`slurm` requires `partition`, `cpus` (a power of two), and `time` (`HH:MM:SS` or `D-HH:MM:SS`), and accepts `account`. Memory follows the CPU count and is not requested separately. A job that needs the whole node uses `wholenode`, or requests 128 CPUs in `shared`. Estimate the time limit from earlier runs and keep it short. `python3 t1_start_compressors.py CONFIG --submit` does nothing on the current machine and submits the same command without `--submit` as a job, as described in [third_party/experiment_launcher/README.md](../third_party/experiment_launcher/README.md).

Each task requires:

- `data_path_list`: one or more input paths. All inputs in one task share a shape.
- `data_shape`: exactly three dimensions, each containing at least seven values.
- `rel_eb_list`: positive relative error bounds.
- `method_list`: one or more compressor definitions.

Optional task fields are:

- `cleanup_after_each_test`: delete the compressed stream and reconstruction after recording metrics.
- `comparison_baseline`: method name used to calculate `CR_DROP_PERCENT`.
- `summary_csv`: project-relative or absolute summary path. It must appear together with `comparison_baseline`.
- `compressed_dir`: project-relative or absolute directory for the compressed streams, each named `<input file name>.<method name>`. The default is the directory of the input.
- `decompressed_dir`: project-relative or absolute directory for the reconstructions, each named `<input file name>.<method name>.bin`. The default is the directory of the input.
- `csv_dir`: project-relative or absolute directory for the per-input CSV files, each named `<input file name>.csv`. The default is the directory of the input.

When several jobs process the same input at the same time, give each job its own `compressed_dir` and `decompressed_dir`, so that their files do not overwrite each other. When a task gives `compressed_dir`, `decompressed_dir`, or `csv_dir`, the input file names in `data_path_list` must be distinct, because the files of all inputs are placed in the same directory.

The short method names are `asz`, `sz3`, `qoz`, `zfp`, and `sperr`. A named method object can set ASZ parameters or read/write a plan:

```json
[
  {
    "data_path_list":["/path/to/data.f32"],
    "data_shape":[100,500,500],
    "rel_eb_list":[0.001,0.0001],
    "method_list":[
      {
        "name":"asz_self_plan",
        "compressor":"asz",
        "write_plan":"plans/{stem}.json"
      },
      {
        "name":"asz_shared_plan",
        "compressor":"asz",
        "read_plan":"plans/shared.json"
      },
      "sz3",
      "qoz"
    ],
    "comparison_baseline":"asz_self_plan",
    "summary_csv":"results/comparison.csv",
    "cleanup_after_each_test":true
  }
]
```

`read_plan` and `write_plan` are mutually exclusive. When a task contains multiple inputs, `write_plan` must contain `{stem}` or `{name}` so files do not overwrite one another.

Supported ASZ method fields include:

- Plan parameters: `pivot_eb_ratio`, `eb_ratio`, `slope_ratio`, `block_pivot_ratio`, `max_layer_num`, `full_predictor_search_layer_num`, and `t_precision`.
- Sampling and selection parameters: `generate_config_sample_stride`, `h1_block_sampling_num`, `stat_eb_ratio`, `predictor_family_suffix_layers`, `predictor_family_sample_blocks`, `predictor_family_sample_point_limit`, `predictor_family_sample_fraction_limit`, `predictor_family_coarse_probe_block_pivot_ratio`, `predictor_family_fine_probe_block_pivot_ratio`, `predictor_family_fine_eb_threshold`, `default_slope_invalid_ratio_threshold`, `default_slope_fallback`, and `default_slope_eb_span`.
- Coefficient settings: `t_min`, `t_max`, and `report_t_histogram`.
- Dataset-wide family override: `predictor_family`, either `cubic` or `quintic`.
- Error-bound-specific block policy: `coarse_block_pivot_ratio` and `fine_block_pivot_ratio`, which must be set together.

The default configuration search samples every fifth value along its two non-prediction axes. The predictor-family selector uses six suffix rounds, eight stratified candidate blocks, a 32,768-value absolute budget, and a 2% relative budget. Its probe block ratio is 3 for `rel_eb>1e-4` and 4 otherwise. These probe settings do not change the formal compression block ratio.

## Maintained experiment groups

- `final_eighteen.json`: authoritative 18-field analysis manifest shared by final RD, throughput, runtime, and aggregate analysis. It contains the selected input paths, shapes, five error bounds, and ASZ/SZ3/QoZ/ZFP/SPERR result paths. It uses a different schema from launcher tasks and is consumed by `evaluation_datasets.py`. `scripts/prepare_final18_rd.py` turns it into launcher configs that carry their Slurm resources, `configs/.final18_rd_*.json` for RD and `configs/.final18_throughput_*.json` for throughput, and the header of that script gives the loop that submits them. APSU 006 is split into one job per error bound, with SPERR in separate jobs, and these jobs can run at the same time.
- `final_seventeen_miranda_density.json` and `final_seventeen_isabel_f24.json`: historical focused runs retained for provenance. They do not define the final field list.
- `isabel_f24_field_finalists.json`: historical screening of five Isabel fields at time step 24. The final evaluation selects PRECIP and QGRAUP.
- `final_twelve_qmcpack_orbital144.json`,`apsu006.json`,and `rtm_middle.json`: historical measurement batches that supply or precede parts of the current evaluation. The final measurements are written to `results/final18/`.
- `isabel_plan_transfer.json`: compact single-plan PRECIP transfer check using time step 24. The manuscript's temporal plan-reuse experiment is generated by `scripts/prepare_temporal_plan_reuse.py` into `configs/.temporal_plan_reuse/` and launched with `scripts/run_temporal_plan_reuse.sbatch`.
- `aramco_plan_transfer.json`: Aramco time-step transfer check.
- `flash_sedov22_field_screen.json`: three-point screening for six FLASH Sedov fields at the retained middle sample. Density is stored in `third_row_candidates.json`; `vlxa`,`vlya`,and `vlza` are constant-zero fields and therefore have no relative-error RD curves.
- `isabel_wind_plan_transfer.json`: non-temporal reuse across the Isabel U, V, and W wind components at time step 24, where every component generates its own plan and applies it to the other two.
- `apsu_plan_transfer.json`: generates plans on APSU 004 and applies them to APSU 006 at the five APSU error bounds. The APSU 006 self-plan reference comes from the final 18-field results.
- `final_eighteen_nyx_baryon.json`: the selected Nyx baryon-density evaluation.
- Dataset-named files such as `aps_kaz.json` and `scale_letkf_pres.json`: small focused runs.

Historical final-eight/final-twelve batches, parameter grids, field screens, and one-off validation or refresh batches were removed after their selected settings were incorporated into the current defaults. Their compact numerical summaries remain under `csv/`, and their complete definitions remain recoverable from Git history.
