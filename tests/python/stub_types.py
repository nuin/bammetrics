"""Calls checked by mypy against bammetrics.pyi (`make wheel-check` runs
`mypy bammetrics.pyi tests/python/stub_types.py`); pytest never imports it.
Each assert_type is the type a caller gets for one form of the API."""
from typing import Any, Literal, assert_type

import bammetrics as bm


def forms(names: list[str]) -> None:
    assert_type(bm.collect("x.bam"), dict[str, Any])
    assert_type(bm.collect("x.bam", ["insert_size", "quality_yield"]), dict[str, Any])
    assert_type(bm.collect("x.bam", ["insert-size"]), bm.Run[None])
    assert_type(bm.collect("x.bam", metrics=["gc-bias"], reference="r.fa", output="o"),
                bm.Run[None])
    assert_type(bm.collect("x.bam", ["wgs"], reference="r.fa", output="o"), bm.Run[None])
    assert_type(bm.collect("x.bam", names), dict[str, Any] | bm.Run[None])
    run = bm.qc("x.bam", output="o", preset="clinical-panel")
    assert_type(run, bm.Run[bm.Verdict])
    assert_type(run.verdict.status, Literal["pass", "warn", "fail", "incomplete"])
    assert_type(bm.check("dir"), bm.Verdict | list[bm.Verdict])
    assert_type(bm.report("dir"), list[str])
    assert_type(bm.report("dir", pdf=True, pdf_font="font.ttf", page_size="letter"), list[str])
    assert_type(bm.report(["a", "b"], output="o", pdf_only=True), list[str])
    assert_type(bm.report(["a", "b"], output="o", cohort=True, pdf=True), list[str])
    assert_type(bm.qc("x.bam", report="pdf"), bm.Run[bm.Verdict])
    assert_type(bm.qc("x.bam", report=["html", "pdf"], page_size="a4"), bm.Run[bm.Verdict])
    assert_type(bm.qc("x.bam", report=False), bm.Run[bm.Verdict])
    try:
        bm.qc("x.bam")
    except bm.InputError as e:
        assert_type(e.run, bm.Run[Any] | None)
    except bm.VerdictError as e:
        assert_type(e.run, bm.Run[bm.Verdict] | None)
    assert_type(bm.tools()[0].verb, str)
    assert_type(bm.presets()[0].hash, str)
    row = bm.bam_index_stats("x.bam")[0]
    assert_type(row["reference"], str)
    assert_type(row["aligned"], int)
    assert_type(bm.build_bam_index("x.bam", output="x.bai")[0]["unaligned"], int)
    assert_type(bm.create_sequence_dictionary("r.fa")[0], dict[str, Any])
    assert_type(bm.view_sam("x.sam", alignment_status="Aligned", header_only=False), bm.Rows[dict[str, Any]])
    assert_type(bm.compare_s_a_ms(["a.bam", "b.bam"], lenient_dup=True, compare_mq=True,
                                  low_mq_threshold=2), bm.Rows[dict[str, Any]])
    assert_type(bm.check_fingerprint("x.bam", genotypes="g.vcf", haplotype_map="m.txt",
                                     output="fp").exit_code, int)
    assert_type(bm.check_terminator_block("x.bam")[0], dict[str, Any])
    assert_type(bm.validate_sam_file("x.bam", mode="SUMMARY", validate_index=False,
                                     index_validation_stringency="NONE").exit_code, int)
    assert_type(bm.collect_sam_error_metrics("x.bam", output="x", reference_sequence="r.fa",
                                             error_metrics=["null", "ERROR:GC_CONTENT"],
                                             file_extension=".txt"), bm.Rows[dict[str, Any]])
    assert_type(bm.bait_designer("t.interval_list", "panel", "r.fa", output_directory="out",
                                 pool_size=0), bm.Rows[dict[str, Any]])
    assert_type(bm.collect_quality_yield_metrics_flow("x.bam", flow_ignore_t0_tag=True,
                                                      flow_fill_empty_bins_value=0.001),
                bm.Rows[dict[str, Any]])
    assert_type(bm.collect_illumina_lane_metrics("run", "out", "x", read_structure="76T8B76T",
                                                 file_extension="txt"), bm.Rows[dict[str, Any]])
    assert_type(bm.check_illumina_directory("run/Data/Intensities/BaseCalls", "25T8B25T", [1, 2],
                                            tile_numbers=1101), bm.Rows[dict[str, Any]])
    assert_type(bm.collect_hi_seq_x_pf_fail_metrics("run/Data/Intensities/BaseCalls", 1, output="out/run",
                                                    prob_explicit_reads=1.0, num_processors=2),
                bm.Rows[dict[str, Any]])
    assert_type(bm.extract_illumina_barcodes("run/Data/Intensities/BaseCalls", [1, 2], "25T8B25T",
                                             barcode=["CAACTCTC"], output="out/m", output_dir="out"),
                bm.Rows[dict[str, Any]])
    assert_type(bm.collect_illumina_basecalling_metrics("run/Data/Intensities/BaseCalls", 1, "25T8B25T",
                                                        input="barcodeData.1", output="out/m"),
                bm.Rows[dict[str, Any]])
    assert_type(bm.illumina_basecalls_to_fastq("run/Data/Intensities/BaseCalls", [1], "25T8B25T", "run15",
                                               output_prefix="out/s", read_name_format="ILLUMINA"),
                bm.Rows[dict[str, Any]])
    assert_type(bm.illumina_basecalls_to_sam("run/Data/Intensities/BaseCalls", [1], "25T8S25T", "run15",
                                             output="out.bam", sample_alias="S1", sequencing_center="BI"),
                bm.Rows[dict[str, Any]])
    assert_type(bm.bpm_to_normalization_manifest_csv("chip.bpm", cluster_file="chip.egt",
                                                     output="chip.bpm.csv"),
                bm.Rows[dict[str, Any]])
    assert_type(bm.compare_gtc_files(["a.gtc", "b.gtc"], illumina_bead_pool_manifest_file="chip.bpm"),
                bm.Rows[dict[str, Any]])
    assert_type(bm.create_extended_illumina_manifest("chip.csv", output="chip.extended.csv",
                                                     report_file="chip.report.txt",
                                                     reference_sequence="b37.fa",
                                                     flag_duplicates=False),
                bm.Rows[dict[str, Any]])
    assert_type(bm.gtc_to_vcf("s.gtc", output="s.vcf", extended_illumina_manifest="chip.extended.csv",
                              cluster_file="chip.egt", illumina_bead_pool_manifest_file="chip.bpm",
                              reference_sequence="b37.fa", sample_alias="S1"),
                bm.Rows[dict[str, Any]])
    assert_type(bm.vcf_to_adpc(["s.vcf"], output="s.adpc.bin", samples_file="s.samples.txt",
                               num_markers_file="s.num_markers.txt"),
                bm.Rows[dict[str, Any]])
    assert_type(bm.collect_fastq_metrics("r1.fastq", fastq2="r2.fastq",
                                         output="o.fastq_metrics"),
                bm.Rows[dict[str, Any]])
    assert_type(bm.collect_variant_qc_metrics("calls.vcf", output="o.variant_qc"),
                bm.Rows[dict[str, Any]])
    assert_type(bm.collect_stratified_concordance_metrics("truth.vcf", "calls.vcf",
                                                          reference_sequence="r.fa",
                                                          output="o.conc"),
                bm.Rows[dict[str, Any]])
    assert_type(bm.collect_identity_metrics("x.bam", sketch_output="x.sketch",
                                            output="o.identity_metrics"),
                bm.Rows[dict[str, Any]])
    assert_type(bm.collect_contamination_metrics("x.bam", min_sites=5000,
                                                 output="o.contamination_metrics"),
                bm.Rows[dict[str, Any]])
    assert_type(bm.collect_relatedness_metrics(["a.sketch", "b.sketch"],
                                               output="o.relatedness_metrics"),
                bm.Rows[dict[str, Any]])
    assert_type(bm.collect_fragment_metrics("x.bam", end_motif_output="o.motifs.txt",
                                            output="o.fragment_metrics"),
                bm.Rows[dict[str, Any]])
    table = bm.read_table("x.insert_size_metrics")
    assert_type(table, bm.Table)
    assert_type(table.to_arrow_ipc(), bytes)
    assert_type(table.dtypes["READ_PAIRS"], Literal["int", "float", "string"])
    assert_type(bm.read_table("x.json", table="histogram").histogram, bm.Table | None)
    assert_type(bm.qc("x.bam", also=["json", "markdown"]), bm.Run[bm.Verdict])
    assert_type(bm.qc("x.bam", also="junit"), bm.Run[bm.Verdict])
    step = bm.step("mark_duplicates", remove_duplicates=True, as_="dedup")
    assert_type(step, bm.Step)
    assert_type(step.role, Literal["transform", "tap", "write", "split", "materialize", "qc"])
    assert_type(bm.Step("write", output="x.bam", index=True).args, list[str])
    chained = bm.chain("x.bam", [step, "insert_size", bm.step("write")], output="o",
                       reference="r.fa", also=["json", "markdown"], format="picard,json")
    assert_type(chained, bm.Run[None])
    assert_type(chained.verdict, None)
    assert_type(chained.stages, list[bm.Stage])
    assert_type(chained.stages[0].records_in, int | None)
    assert_type(chained.stages[0].status,
                Literal["ok", "failed", "stopped", "not_run", "skipped"])
    assert_type(bm.chain("x.bam", names, resume=True, output="o"), bm.Run[None])
    assert_type(bm.step("qc", preset="generic", fail_on="warn"), bm.Step)
    assert_type(bm.chain("x.bam", names, threads=2), bm.Run[None])
    assert_type(bm.chain(plan="plan.toml", output="o"), bm.Run[None])
    assert_type(bm.chain("x.bam", "insert_size", dry_run=True), str)
    assert_type(bm.chain("x.bam", step, dry_run=bool(names)), bm.Run[None] | str)
    assert_type(bm.chain("x.bam", ["mark_duplicates"], output="r.bam", config=False),
                bm.Run[None])
    assert_type(bm.chain("x.bam", recipe="qc-only", output="o"), bm.Run[None])
    assert_type(bm.recipe("downsample", "x.bam", output="d.bam",
                          set={"downsample-sam.probability": 0.1}), bm.Run[None] | str)
    assert_type(run.stages, list[bm.Stage])
    doctor = bm.doctor("x.bam", reference="r.fa", expect_sex="male", records=100)
    assert_type(doctor, bm.Doctor)
    assert_type(doctor.checks[0].status, Literal["pass", "warn", "fail", "skip"])
    assert_type(doctor["eof"].reason, str)
