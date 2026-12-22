# Rules: opt-in advanced interpretation steps.
#
# Python steps are implemented in workflow/scripts/advanced_steps.py; R steps
# call step_pathway_activity_de.R / step_robustness.R / step_isoform_dtu.R.
# All steps read only active manifest-declared inputs and write a manifest
# under results/<step>/<step>.manifest.json.

rule de_uncertainty:
    input:
        unpack(advanced_step_inputs_for("de_uncertainty")),
    output:
        manifest = norm_smk_path(os.path.join(RESULTS, "de_uncertainty", "de_uncertainty.manifest.json")),
    params:
        step = "de_uncertainty",
        root = ROOT,
        results_dir = RESULTS,
        config = os.path.join(ROOT, "config", "config.yaml"),
        out_dir = _root_path(os.path.join(RESULTS, "de_uncertainty")),
        config_b64 = effective_config_b64(),
        models_b64 = gene_panels_models_b64(),
        log_file = os.path.join(LOGS, "de_uncertainty.log"),
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("de_uncertainty_mem_mb", 4000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "de_uncertainty.tsv")
    log:
        os.path.join(LOGS, "de_uncertainty.log"),
    shell:
        """
        mkdir -p "$(dirname {params.log_file:q})"
        python3 workflow/scripts/advanced_steps.py --step {params.step:q} --root {params.root:q} --results-dir {params.results_dir:q} --out-dir {params.out_dir:q} --config {params.config:q} --config-b64 {params.config_b64:q} --models-b64 {params.models_b64:q} > {params.log_file:q} 2>&1
        test -s {output.manifest:q}
        """

rule enrichment_modules:
    input:
        unpack(advanced_step_inputs_for("enrichment_modules")),
    output:
        manifest = norm_smk_path(os.path.join(RESULTS, "enrichment_modules", "enrichment_modules.manifest.json")),
    params:
        step = "enrichment_modules",
        root = ROOT,
        results_dir = RESULTS,
        config = os.path.join(ROOT, "config", "config.yaml"),
        out_dir = _root_path(os.path.join(RESULTS, "enrichment_modules")),
        config_b64 = effective_config_b64(),
        models_b64 = gene_panels_models_b64(),
        log_file = os.path.join(LOGS, "enrichment_modules.log"),
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("enrichment_modules_mem_mb", 4000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "enrichment_modules.tsv")
    log:
        os.path.join(LOGS, "enrichment_modules.log"),
    shell:
        """
        mkdir -p "$(dirname {params.log_file:q})"
        python3 workflow/scripts/advanced_steps.py --step {params.step:q} --root {params.root:q} --results-dir {params.results_dir:q} --out-dir {params.out_dir:q} --config {params.config:q} --config-b64 {params.config_b64:q} --models-b64 {params.models_b64:q} > {params.log_file:q} 2>&1
        test -s {output.manifest:q}
        """

rule pathway_activity_de:
    input:
        unpack(advanced_step_inputs_for("pathway_activity_de")),
    output:
        manifest = norm_smk_path(os.path.join(RESULTS, "pathway_activity_de", "pathway_activity_de.manifest.json")),
    params:
        step = "pathway_activity_de",
        root = ROOT,
        results_dir = RESULTS,
        config = os.path.join(ROOT, "config", "config.yaml"),
        out_dir = _root_path(os.path.join(RESULTS, "pathway_activity_de")),
        config_b64 = effective_config_b64(),
        models_b64 = gene_panels_models_b64(),
        log_file = os.path.join(LOGS, "pathway_activity_de.log"),
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("pathway_activity_de_mem_mb", 8000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "pathway_activity_de.tsv")
    log:
        os.path.join(LOGS, "pathway_activity_de.log"),
    shell:
        """
        mkdir -p "$(dirname {params.log_file:q})"
        python3 workflow/scripts/advanced_steps.py --step {params.step:q} --root {params.root:q} --results-dir {params.results_dir:q} --out-dir {params.out_dir:q} --config {params.config:q} --config-b64 {params.config_b64:q} --models-b64 {params.models_b64:q} > {params.log_file:q} 2>&1
        test -s {output.manifest:q}
        """

rule plant_annotation:
    input:
        unpack(advanced_step_inputs_for("plant_annotation")),
    output:
        manifest = norm_smk_path(os.path.join(RESULTS, "plant_annotation", "plant_annotation.manifest.json")),
    params:
        step = "plant_annotation",
        root = ROOT,
        results_dir = RESULTS,
        config = os.path.join(ROOT, "config", "config.yaml"),
        out_dir = _root_path(os.path.join(RESULTS, "plant_annotation")),
        config_b64 = effective_config_b64(),
        models_b64 = gene_panels_models_b64(),
        log_file = os.path.join(LOGS, "plant_annotation.log"),
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("plant_annotation_mem_mb", 4000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "plant_annotation.tsv")
    log:
        os.path.join(LOGS, "plant_annotation.log"),
    shell:
        """
        mkdir -p "$(dirname {params.log_file:q})"
        python3 workflow/scripts/advanced_steps.py --step {params.step:q} --root {params.root:q} --results-dir {params.results_dir:q} --out-dir {params.out_dir:q} --config {params.config:q} --config-b64 {params.config_b64:q} --models-b64 {params.models_b64:q} > {params.log_file:q} 2>&1
        test -s {output.manifest:q}
        """

rule regulator_activity:
    input:
        unpack(advanced_step_inputs_for("regulator_activity")),
    output:
        manifest = norm_smk_path(os.path.join(RESULTS, "regulator_activity", "regulator_activity.manifest.json")),
    params:
        step = "regulator_activity",
        root = ROOT,
        results_dir = RESULTS,
        config = os.path.join(ROOT, "config", "config.yaml"),
        out_dir = _root_path(os.path.join(RESULTS, "regulator_activity")),
        config_b64 = effective_config_b64(),
        models_b64 = gene_panels_models_b64(),
        log_file = os.path.join(LOGS, "regulator_activity.log"),
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("regulator_activity_mem_mb", 8000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "regulator_activity.tsv")
    log:
        os.path.join(LOGS, "regulator_activity.log"),
    shell:
        """
        mkdir -p "$(dirname {params.log_file:q})"
        python3 workflow/scripts/advanced_steps.py --step {params.step:q} --root {params.root:q} --results-dir {params.results_dir:q} --out-dir {params.out_dir:q} --config {params.config:q} --config-b64 {params.config_b64:q} --models-b64 {params.models_b64:q} > {params.log_file:q} 2>&1
        test -s {output.manifest:q}
        """

rule contrast_meta:
    input:
        unpack(advanced_step_inputs_for("contrast_meta")),
    output:
        manifest = norm_smk_path(os.path.join(RESULTS, "contrast_meta", "contrast_meta.manifest.json")),
    params:
        step = "contrast_meta",
        root = ROOT,
        results_dir = RESULTS,
        config = os.path.join(ROOT, "config", "config.yaml"),
        out_dir = _root_path(os.path.join(RESULTS, "contrast_meta")),
        config_b64 = effective_config_b64(),
        models_b64 = gene_panels_models_b64(),
        log_file = os.path.join(LOGS, "contrast_meta.log"),
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("contrast_meta_mem_mb", 4000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "contrast_meta.tsv")
    log:
        os.path.join(LOGS, "contrast_meta.log"),
    shell:
        """
        mkdir -p "$(dirname {params.log_file:q})"
        python3 workflow/scripts/advanced_steps.py --step {params.step:q} --root {params.root:q} --results-dir {params.results_dir:q} --out-dir {params.out_dir:q} --config {params.config:q} --config-b64 {params.config_b64:q} --models-b64 {params.models_b64:q} > {params.log_file:q} 2>&1
        test -s {output.manifest:q}
        """

rule robustness:
    input:
        unpack(advanced_step_inputs_for("robustness")),
    output:
        manifest = norm_smk_path(os.path.join(RESULTS, "robustness", "robustness.manifest.json")),
    params:
        step = "robustness",
        root = ROOT,
        results_dir = RESULTS,
        config = os.path.join(ROOT, "config", "config.yaml"),
        out_dir = _root_path(os.path.join(RESULTS, "robustness")),
        config_b64 = effective_config_b64(),
        models_b64 = gene_panels_models_b64(),
        log_file = os.path.join(LOGS, "robustness.log"),
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("robustness_mem_mb", 16000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "robustness.tsv")
    log:
        os.path.join(LOGS, "robustness.log"),
    shell:
        """
        mkdir -p "$(dirname {params.log_file:q})"
        python3 workflow/scripts/advanced_steps.py --step {params.step:q} --root {params.root:q} --results-dir {params.results_dir:q} --out-dir {params.out_dir:q} --config {params.config:q} --config-b64 {params.config_b64:q} --models-b64 {params.models_b64:q} > {params.log_file:q} 2>&1
        test -s {output.manifest:q}
        """

rule isoform_dtu:
    input:
        unpack(advanced_step_inputs_for("isoform_dtu")),
    output:
        manifest = norm_smk_path(os.path.join(RESULTS, "isoform_dtu", "isoform_dtu.manifest.json")),
    params:
        step = "isoform_dtu",
        root = ROOT,
        results_dir = RESULTS,
        config = os.path.join(ROOT, "config", "config.yaml"),
        out_dir = _root_path(os.path.join(RESULTS, "isoform_dtu")),
        config_b64 = effective_config_b64(),
        models_b64 = gene_panels_models_b64(),
        log_file = os.path.join(LOGS, "isoform_dtu.log"),
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("isoform_dtu_mem_mb", 16000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "isoform_dtu.tsv")
    log:
        os.path.join(LOGS, "isoform_dtu.log"),
    shell:
        """
        mkdir -p "$(dirname {params.log_file:q})"
        python3 workflow/scripts/advanced_steps.py --step {params.step:q} --root {params.root:q} --results-dir {params.results_dir:q} --out-dir {params.out_dir:q} --config {params.config:q} --config-b64 {params.config_b64:q} --models-b64 {params.models_b64:q} > {params.log_file:q} 2>&1
        test -s {output.manifest:q}
        """

rule external_validation:
    input:
        unpack(advanced_step_inputs_for("external_validation")),
    output:
        manifest = norm_smk_path(os.path.join(RESULTS, "external_validation", "external_validation.manifest.json")),
    params:
        step = "external_validation",
        root = ROOT,
        results_dir = RESULTS,
        config = os.path.join(ROOT, "config", "config.yaml"),
        out_dir = _root_path(os.path.join(RESULTS, "external_validation")),
        config_b64 = effective_config_b64(),
        models_b64 = gene_panels_models_b64(),
        log_file = os.path.join(LOGS, "external_validation.log"),
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("external_validation_mem_mb", 4000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "external_validation.tsv")
    log:
        os.path.join(LOGS, "external_validation.log"),
    shell:
        """
        mkdir -p "$(dirname {params.log_file:q})"
        python3 workflow/scripts/advanced_steps.py --step {params.step:q} --root {params.root:q} --results-dir {params.results_dir:q} --out-dir {params.out_dir:q} --config {params.config:q} --config-b64 {params.config_b64:q} --models-b64 {params.models_b64:q} > {params.log_file:q} 2>&1
        test -s {output.manifest:q}
        """

rule reporting_checklist:
    input:
        unpack(advanced_step_inputs_for("reporting_checklist")),
    output:
        manifest = norm_smk_path(os.path.join(RESULTS, "reporting_checklist", "reporting_checklist.manifest.json")),
    params:
        step = "reporting_checklist",
        root = ROOT,
        results_dir = RESULTS,
        config = os.path.join(ROOT, "config", "config.yaml"),
        out_dir = _root_path(os.path.join(RESULTS, "reporting_checklist")),
        config_b64 = effective_config_b64(),
        models_b64 = gene_panels_models_b64(),
        log_file = os.path.join(LOGS, "reporting_checklist.log"),
    threads: 1
    resources:
        mem_mb = config.get("resources", {}).get("reporting_checklist_mem_mb", 2000),
    benchmark:
        os.path.join(LOGS, "benchmarks", "reporting_checklist.tsv")
    log:
        os.path.join(LOGS, "reporting_checklist.log"),
    shell:
        """
        mkdir -p "$(dirname {params.log_file:q})"
        python3 workflow/scripts/advanced_steps.py --step {params.step:q} --root {params.root:q} --results-dir {params.results_dir:q} --out-dir {params.out_dir:q} --config {params.config:q} --config-b64 {params.config_b64:q} --models-b64 {params.models_b64:q} > {params.log_file:q} 2>&1
        test -s {output.manifest:q}
        """
