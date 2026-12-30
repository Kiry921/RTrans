# Environment upgrade and lockfile procedure (issue #74)

RTrans separates the micromamba/conda **specification**
(`workflow/envs/rtrans.yaml`) from the exact linux-64 build set
(`workflow/envs/rtrans.lock.linux-64.txt`, `@EXPLICIT` URL list). CI validates
the spec/lock pair in `lockfile-check` and runs the offline `ci_smoke` and
`ci_inferential` fixtures from the lockfile in `lockfile-e2e`.

## Supported edgeR / limma pair

The supported modern-DE pair is **edgeR 4.10.7 + limma 3.68.5** on R 4.5.3,
matching the production server environment and the pinned Bioconductor CI
environment:

- `workflow/envs/rtrans.yaml` pins `bioconductor-edger=4.10.7` and
  `bioconductor-limma=3.68.5`.
- `workflow/envs/rtrans-bioc-ci.yaml` pins the same versions.
- `workflow/envs/rtrans.lock.linux-64.txt` contains the exact Bioconda builds
  selected by micromamba from that specification.

The server environment (`/local/klimovKA/envs/rtrans`) must match the committed
lockfile because validation runs and real-reference baselines are produced in
that environment. A mismatch (for example edgeR 4.10.7 on the server while the
lockfile pins 4.8.2) means CI and local/server runs use different estimators and
their numerical outputs cannot be compared reproducibly. The existing real
Atlant reference baseline was refreshed with R 4.5.3 / Bioconda edgeR 4.10.7 /
limma 3.68.5; the lockfile now encodes those versions instead of the older
4.8.2 / 3.66.0 pair.

## API compatibility

edgeR 4.10 renamed `calcNormFactors()` to `normLibSizes()`. RTrans uses
`modern_de_edger_norm_function()` / `modern_de_norm_lib_sizes()` in
`workflow/scripts/modern_de_shared.R`, preferring `edgeR::normLibSizes()` when
exported and falling back to `edgeR::calcNormFactors()` for older supported
edgeR builds. The actual function name, TMM method and edgeR/limma versions are
recorded in the `modern_de` DE stage and final manifests, as well as in
`run_manifest.json` and `publication/software_versions.tsv`.

## Upgrade procedure

1. Update the version pins in `workflow/envs/rtrans.yaml` and
   `workflow/envs/rtrans-bioc-ci.yaml` together (and adjust any R API
   compatibility code/tests).
2. Rebuild a **clean** lockfile in a temporary prefix from the specification
   (never mutate an existing production environment):

   ```bash
   export MAMBA_ROOT_PREFIX="$HOME/micromamba"
   micromamba create -y -p /tmp/rtrans-lock -f workflow/envs/rtrans.yaml
   {
     printf '# platform: linux-64\n@EXPLICIT\n'
     micromamba list -p /tmp/rtrans-lock --explicit | grep '^https://'
   } > workflow/envs/rtrans.lock.linux-64.txt
   micromamba env remove -y -p /tmp/rtrans-lock
   ```

   `bin/check_env_lock.py` requires the `# platform: linux-64` header and the
   `@EXPLICIT` marker; the `grep` drops micromamba's informational first line.
   If the channel is blocked, retry with
   `BIOCONDUCTOR_MIRROR=https://bioconductor.posit.co`.

3. Validate the specification/lock pair and CI wiring:

   ```bash
   python bin/check_env_lock.py
   python -m unittest discover -s tests -p "test_env_lock.py" -v
   python -m unittest discover -s tests -p "test_bioc_ci.py" -v
   ```

4. Run the R unit suite and the Bioconductor integration job locally in the
   matching environment. Review/refresh `tests/reference/bioc/baseline.json`
   only for intentional numerical changes:

   ```bash
   Rscript tests/test_bioc_integration.R
   Rscript tests/bioc/update_baselines.R   # only after reviewing diffs
   ```

5. Refresh the real-reference Atlant baseline with the pinned environment using
   the procedure in `tests/reference/real_atlant_2026/README.md` and update its
   provenance/freshness policy.

6. Document the change (including any changed numeric baselines) and let CI
   run `lockfile-check`, `lockfile-e2e`, `bioc-integration` and `python-tests`
   to green before merging.

## Why the spec and lock must be rebuilt together

Adding a version constraint to `rtrans.yaml` without rebuilding the lockfile
fails `bin/check_env_lock.py`; rebuilding the lockfile without updating the
Bioc CI pins lets `bioc-integration` test a different edgeR/limma pair from the
production workflow. Both files must change in the same commit, followed by a
baseline refresh in the matching environment.
