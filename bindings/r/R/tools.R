# Generated from crates/core/src/registry.rs (UPDATE_R=1 cargo test -p bammetrics-core r_functions); do not edit.

#' CollectInsertSizeMetrics: one row per pair orientation and accumulation unit, keyed by
#' Picard's column names; the metrics file adds the insert size histogram.
#' @param input character (Picard INPUT)
#' @param deviations numeric (Picard DEVIATIONS)
#' @param histogram_width integer (Picard HISTOGRAM_WIDTH)
#' @param minimum_histogram_width integer (Picard MINIMUM_HISTOGRAM_WIDTH)
#' @param minimum_pct numeric (Picard MINIMUM_PCT)
#' @param include_duplicates logical (Picard INCLUDE_DUPLICATES)
#' @param metric_accumulation_level character vector (Picard METRIC_ACCUMULATION_LEVEL)
#' @param output character (Picard OUTPUT)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @param assume_sorted logical (Picard ASSUME_SORTED)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_insert_size_metrics <- function(input, deviations = NULL, histogram_width = NULL, minimum_histogram_width = NULL, minimum_pct = NULL, include_duplicates = NULL, metric_accumulation_level = NULL, output = NULL, validation_stringency = NULL, assume_sorted = NULL, reference_sequence = NULL) {
  .bm_tool("CollectInsertSizeMetrics", list(INPUT = input, DEVIATIONS = deviations, HISTOGRAM_WIDTH = histogram_width, MINIMUM_HISTOGRAM_WIDTH = minimum_histogram_width, MINIMUM_PCT = minimum_pct, INCLUDE_DUPLICATES = include_duplicates, METRIC_ACCUMULATION_LEVEL = metric_accumulation_level, OUTPUT = output, VALIDATION_STRINGENCY = validation_stringency, ASSUME_SORTED = assume_sorted, REFERENCE_SEQUENCE = reference_sequence))
}

#' CollectAlignmentSummaryMetrics: one row per CATEGORY of each accumulation unit, keyed
#' by Picard's column names; the metrics file adds the read length histograms.
#' @param input character (Picard INPUT)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param max_insert_size integer (Picard MAX_INSERT_SIZE)
#' @param expected_pair_orientations character vector (Picard EXPECTED_PAIR_ORIENTATIONS)
#' @param adapter_sequence character vector (Picard ADAPTER_SEQUENCE)
#' @param metric_accumulation_level character vector (Picard METRIC_ACCUMULATION_LEVEL)
#' @param is_bisulfite_sequenced logical (Picard IS_BISULFITE_SEQUENCED)
#' @param collect_alignment_information logical (Picard COLLECT_ALIGNMENT_INFORMATION)
#' @param stop_after integer (Picard STOP_AFTER)
#' @param output character (Picard OUTPUT)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @param assume_sorted logical (Picard ASSUME_SORTED)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_alignment_summary_metrics <- function(input, reference_sequence = NULL, max_insert_size = NULL, expected_pair_orientations = NULL, adapter_sequence = NULL, metric_accumulation_level = NULL, is_bisulfite_sequenced = NULL, collect_alignment_information = NULL, stop_after = NULL, output = NULL, validation_stringency = NULL, assume_sorted = NULL) {
  .bm_tool("CollectAlignmentSummaryMetrics", list(INPUT = input, REFERENCE_SEQUENCE = reference_sequence, MAX_INSERT_SIZE = max_insert_size, EXPECTED_PAIR_ORIENTATIONS = expected_pair_orientations, ADAPTER_SEQUENCE = adapter_sequence, METRIC_ACCUMULATION_LEVEL = metric_accumulation_level, IS_BISULFITE_SEQUENCED = is_bisulfite_sequenced, COLLECT_ALIGNMENT_INFORMATION = collect_alignment_information, STOP_AFTER = stop_after, OUTPUT = output, VALIDATION_STRINGENCY = validation_stringency, ASSUME_SORTED = assume_sorted))
}

#' CollectQualityYieldMetrics: one row of read, base and Q20/Q30 totals.
#' @param input character (Picard INPUT)
#' @param use_original_qualities logical (Picard USE_ORIGINAL_QUALITIES)
#' @param include_secondary_alignments logical (Picard INCLUDE_SECONDARY_ALIGNMENTS)
#' @param include_supplemental_alignments logical (Picard INCLUDE_SUPPLEMENTAL_ALIGNMENTS)
#' @param flow_mode logical (Picard FLOW_MODE)
#' @param stop_after integer (Picard STOP_AFTER)
#' @param output character (Picard OUTPUT)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @param assume_sorted logical (Picard ASSUME_SORTED)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_quality_yield_metrics <- function(input, use_original_qualities = NULL, include_secondary_alignments = NULL, include_supplemental_alignments = NULL, flow_mode = NULL, stop_after = NULL, output = NULL, validation_stringency = NULL, assume_sorted = NULL, reference_sequence = NULL) {
  .bm_tool("CollectQualityYieldMetrics", list(INPUT = input, USE_ORIGINAL_QUALITIES = use_original_qualities, INCLUDE_SECONDARY_ALIGNMENTS = include_secondary_alignments, INCLUDE_SUPPLEMENTAL_ALIGNMENTS = include_supplemental_alignments, FLOW_MODE = flow_mode, STOP_AFTER = stop_after, OUTPUT = output, VALIDATION_STRINGENCY = validation_stringency, ASSUME_SORTED = assume_sorted, REFERENCE_SEQUENCE = reference_sequence))
}

#' QualityScoreDistribution: the histogram, one row per quality: QUALITY, COUNT_OF_Q and
#' COUNT_OF_OQ (only when a counted base has OQ).
#' @param input character (Picard INPUT)
#' @param aligned_reads_only logical (Picard ALIGNED_READS_ONLY)
#' @param pf_reads_only logical (Picard PF_READS_ONLY)
#' @param include_no_calls logical (Picard INCLUDE_NO_CALLS)
#' @param stop_after integer (Picard STOP_AFTER)
#' @param output character (Picard OUTPUT)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @param assume_sorted logical (Picard ASSUME_SORTED)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
quality_score_distribution <- function(input, aligned_reads_only = NULL, pf_reads_only = NULL, include_no_calls = NULL, stop_after = NULL, output = NULL, validation_stringency = NULL, assume_sorted = NULL, reference_sequence = NULL) {
  .bm_tool("QualityScoreDistribution", list(INPUT = input, ALIGNED_READS_ONLY = aligned_reads_only, PF_READS_ONLY = pf_reads_only, INCLUDE_NO_CALLS = include_no_calls, STOP_AFTER = stop_after, OUTPUT = output, VALIDATION_STRINGENCY = validation_stringency, ASSUME_SORTED = assume_sorted, REFERENCE_SEQUENCE = reference_sequence))
}

#' MeanQualityByCycle: the histogram, one row per cycle: CYCLE, MEAN_QUALITY and
#' MEAN_ORIGINAL_QUALITY (only when a record has OQ; 0 at a cycle without an OQ mean).
#' @param input character (Picard INPUT)
#' @param aligned_reads_only logical (Picard ALIGNED_READS_ONLY)
#' @param pf_reads_only logical (Picard PF_READS_ONLY)
#' @param stop_after integer (Picard STOP_AFTER)
#' @param output character (Picard OUTPUT)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @param assume_sorted logical (Picard ASSUME_SORTED)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
mean_quality_by_cycle <- function(input, aligned_reads_only = NULL, pf_reads_only = NULL, stop_after = NULL, output = NULL, validation_stringency = NULL, assume_sorted = NULL, reference_sequence = NULL) {
  .bm_tool("MeanQualityByCycle", list(INPUT = input, ALIGNED_READS_ONLY = aligned_reads_only, PF_READS_ONLY = pf_reads_only, STOP_AFTER = stop_after, OUTPUT = output, VALIDATION_STRINGENCY = validation_stringency, ASSUME_SORTED = assume_sorted, REFERENCE_SEQUENCE = reference_sequence))
}

#' CollectBaseDistributionByCycle: one row per read end and cycle (READ_END, CYCLE, PCT_A,
#' PCT_C, PCT_G, PCT_T, PCT_N on a 0 to 100 scale).
#' @param input character (Picard INPUT)
#' @param aligned_reads_only logical (Picard ALIGNED_READS_ONLY)
#' @param pf_reads_only logical (Picard PF_READS_ONLY)
#' @param stop_after integer (Picard STOP_AFTER)
#' @param output character (Picard OUTPUT)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @param assume_sorted logical (Picard ASSUME_SORTED)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_base_distribution_by_cycle <- function(input, aligned_reads_only = NULL, pf_reads_only = NULL, stop_after = NULL, output = NULL, validation_stringency = NULL, assume_sorted = NULL, reference_sequence = NULL) {
  .bm_tool("CollectBaseDistributionByCycle", list(INPUT = input, ALIGNED_READS_ONLY = aligned_reads_only, PF_READS_ONLY = pf_reads_only, STOP_AFTER = stop_after, OUTPUT = output, VALIDATION_STRINGENCY = validation_stringency, ASSUME_SORTED = assume_sorted, REFERENCE_SEQUENCE = reference_sequence))
}

#' CollectDuplicateMetrics: one row per library, from the duplicate flags already in the
#' file; the metrics file goes to METRICS_FILE.
#' @param input character (Picard INPUT)
#' @param output character (Picard METRICS_FILE)
#' @param stop_after integer (Picard STOP_AFTER)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @param assume_sorted logical (Picard ASSUME_SORTED)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_duplicate_metrics <- function(input, output = NULL, stop_after = NULL, validation_stringency = NULL, assume_sorted = NULL, reference_sequence = NULL) {
  .bm_tool("CollectDuplicateMetrics", list(INPUT = input, METRICS_FILE = output, STOP_AFTER = stop_after, VALIDATION_STRINGENCY = validation_stringency, ASSUME_SORTED = assume_sorted, REFERENCE_SEQUENCE = reference_sequence))
}

#' AccumulateQualityYieldMetrics: QualityYieldMetrics files (a list of paths) merged into
#' one row.
#' @param input character vector (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
accumulate_quality_yield_metrics <- function(input, output = NULL) {
  .bm_tool("AccumulateQualityYieldMetrics", list(INPUT = input, OUTPUT = output))
}

#' CollectGcBiasMetrics: the detail rows (Picard's OUTPUT file), one row per GC bin,
#' accumulation unit and READS_USED value; SUMMARY_OUTPUT gets the GcBiasSummaryMetrics
#' file.
#' @param input character (Picard INPUT)
#' @param summary_output character (Picard SUMMARY_OUTPUT)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param scan_window_size integer (Picard SCAN_WINDOW_SIZE)
#' @param minimum_genome_fraction numeric (Picard MINIMUM_GENOME_FRACTION)
#' @param is_bisulfite_sequenced logical (Picard IS_BISULFITE_SEQUENCED)
#' @param metric_accumulation_level character vector (Picard METRIC_ACCUMULATION_LEVEL)
#' @param also_ignore_duplicates logical (Picard ALSO_IGNORE_DUPLICATES)
#' @param stop_after integer (Picard STOP_AFTER)
#' @param output character (Picard OUTPUT)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @param assume_sorted logical (Picard ASSUME_SORTED)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_gc_bias_metrics <- function(input, summary_output, reference_sequence, scan_window_size = NULL, minimum_genome_fraction = NULL, is_bisulfite_sequenced = NULL, metric_accumulation_level = NULL, also_ignore_duplicates = NULL, stop_after = NULL, output = NULL, validation_stringency = NULL, assume_sorted = NULL) {
  .bm_tool("CollectGcBiasMetrics", list(INPUT = input, SUMMARY_OUTPUT = summary_output, REFERENCE_SEQUENCE = reference_sequence, SCAN_WINDOW_SIZE = scan_window_size, MINIMUM_GENOME_FRACTION = minimum_genome_fraction, IS_BISULFITE_SEQUENCED = is_bisulfite_sequenced, METRIC_ACCUMULATION_LEVEL = metric_accumulation_level, ALSO_IGNORE_DUPLICATES = also_ignore_duplicates, STOP_AFTER = stop_after, OUTPUT = output, VALIDATION_STRINGENCY = validation_stringency, ASSUME_SORTED = assume_sorted))
}

#' CollectMultipleMetrics: every PROGRAM on one read of the BAM, each written to OUTPUT
#' plus its Picard extension (plus FILE_EXTENSION); Python returns one row per file: file
#' and rows.
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param stop_after integer (Picard STOP_AFTER)
#' @param metric_accumulation_level character vector (Picard METRIC_ACCUMULATION_LEVEL)
#' @param file_extension character (Picard FILE_EXTENSION)
#' @param program character vector (Picard PROGRAM)
#' @param extra_argument character vector (Picard EXTRA_ARGUMENT)
#' @param intervals character (Picard INTERVALS)
#' @param db_snp character (Picard DB_SNP)
#' @param include_unpaired logical (Picard INCLUDE_UNPAIRED)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @param assume_sorted logical (Picard ASSUME_SORTED)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_multiple_metrics <- function(input, output, reference_sequence = NULL, stop_after = NULL, metric_accumulation_level = NULL, file_extension = NULL, program = NULL, extra_argument = NULL, intervals = NULL, db_snp = NULL, include_unpaired = NULL, validation_stringency = NULL, assume_sorted = NULL) {
  .bm_tool("CollectMultipleMetrics", list(INPUT = input, OUTPUT = output, REFERENCE_SEQUENCE = reference_sequence, STOP_AFTER = stop_after, METRIC_ACCUMULATION_LEVEL = metric_accumulation_level, FILE_EXTENSION = file_extension, PROGRAM = program, EXTRA_ARGUMENT = extra_argument, INTERVALS = intervals, DB_SNP = db_snp, INCLUDE_UNPAIRED = include_unpaired, VALIDATION_STRINGENCY = validation_stringency, ASSUME_SORTED = assume_sorted))
}

#' EstimateLibraryComplexity: one row per library (DuplicationMetrics columns) from read
#' sequences alone; the input may be unaligned, or several files. The metrics file adds
#' the duplication_group_count histogram.
#' @param input character vector (Picard INPUT)
#' @param min_identical_bases integer (Picard MIN_IDENTICAL_BASES)
#' @param max_diff_rate numeric (Picard MAX_DIFF_RATE)
#' @param min_mean_quality integer (Picard MIN_MEAN_QUALITY)
#' @param max_group_ratio integer (Picard MAX_GROUP_RATIO)
#' @param barcode_tag character (Picard BARCODE_TAG)
#' @param read_one_barcode_tag character (Picard READ_ONE_BARCODE_TAG)
#' @param read_two_barcode_tag character (Picard READ_TWO_BARCODE_TAG)
#' @param max_read_length integer (Picard MAX_READ_LENGTH)
#' @param min_group_count integer (Picard MIN_GROUP_COUNT)
#' @param read_name_regex character (Picard READ_NAME_REGEX)
#' @param optical_duplicate_pixel_distance integer (Picard OPTICAL_DUPLICATE_PIXEL_DISTANCE)
#' @param max_optical_duplicate_set_size integer (Picard MAX_OPTICAL_DUPLICATE_SET_SIZE)
#' @param tmp_dir character vector (Picard TMP_DIR)
#' @param output character (Picard OUTPUT)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
estimate_library_complexity <- function(input, min_identical_bases = NULL, max_diff_rate = NULL, min_mean_quality = NULL, max_group_ratio = NULL, barcode_tag = NULL, read_one_barcode_tag = NULL, read_two_barcode_tag = NULL, max_read_length = NULL, min_group_count = NULL, read_name_regex = NULL, optical_duplicate_pixel_distance = NULL, max_optical_duplicate_set_size = NULL, tmp_dir = NULL, output = NULL, validation_stringency = NULL, reference_sequence = NULL) {
  .bm_tool("EstimateLibraryComplexity", list(INPUT = input, MIN_IDENTICAL_BASES = min_identical_bases, MAX_DIFF_RATE = max_diff_rate, MIN_MEAN_QUALITY = min_mean_quality, MAX_GROUP_RATIO = max_group_ratio, BARCODE_TAG = barcode_tag, READ_ONE_BARCODE_TAG = read_one_barcode_tag, READ_TWO_BARCODE_TAG = read_two_barcode_tag, MAX_READ_LENGTH = max_read_length, MIN_GROUP_COUNT = min_group_count, READ_NAME_REGEX = read_name_regex, OPTICAL_DUPLICATE_PIXEL_DISTANCE = optical_duplicate_pixel_distance, MAX_OPTICAL_DUPLICATE_SET_SIZE = max_optical_duplicate_set_size, TMP_DIR = tmp_dir, OUTPUT = output, VALIDATION_STRINGENCY = validation_stringency, REFERENCE_SEQUENCE = reference_sequence))
}

#' CollectWgsMetrics: one row of the 32 WgsMetrics columns; the metrics file adds the
#' coverage histogram.
#' @param input character (Picard INPUT)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param minimum_mapping_quality integer (Picard MINIMUM_MAPPING_QUALITY)
#' @param minimum_base_quality integer (Picard MINIMUM_BASE_QUALITY)
#' @param coverage_cap integer (Picard COVERAGE_CAP)
#' @param locus_accumulation_cap integer (Picard LOCUS_ACCUMULATION_CAP)
#' @param stop_after integer (Picard STOP_AFTER)
#' @param include_bq_histogram logical (Picard INCLUDE_BQ_HISTOGRAM)
#' @param count_unpaired logical (Picard COUNT_UNPAIRED)
#' @param sample_size integer (Picard SAMPLE_SIZE)
#' @param intervals character (Picard INTERVALS)
#' @param use_fast_algorithm logical (Picard USE_FAST_ALGORITHM)
#' @param read_length integer (Picard READ_LENGTH)
#' @param output character (Picard OUTPUT)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_wgs_metrics <- function(input, reference_sequence, minimum_mapping_quality = NULL, minimum_base_quality = NULL, coverage_cap = NULL, locus_accumulation_cap = NULL, stop_after = NULL, include_bq_histogram = NULL, count_unpaired = NULL, sample_size = NULL, intervals = NULL, use_fast_algorithm = NULL, read_length = NULL, output = NULL, validation_stringency = NULL) {
  .bm_tool("CollectWgsMetrics", list(INPUT = input, REFERENCE_SEQUENCE = reference_sequence, MINIMUM_MAPPING_QUALITY = minimum_mapping_quality, MINIMUM_BASE_QUALITY = minimum_base_quality, COVERAGE_CAP = coverage_cap, LOCUS_ACCUMULATION_CAP = locus_accumulation_cap, STOP_AFTER = stop_after, INCLUDE_BQ_HISTOGRAM = include_bq_histogram, COUNT_UNPAIRED = count_unpaired, SAMPLE_SIZE = sample_size, INTERVALS = intervals, USE_FAST_ALGORITHM = use_fast_algorithm, READ_LENGTH = read_length, OUTPUT = output, VALIDATION_STRINGENCY = validation_stringency))
}

#' CollectRawWgsMetrics: CollectWgsMetrics with MINIMUM_MAPPING_QUALITY 0,
#' MINIMUM_BASE_QUALITY 3, COVERAGE_CAP 100000 and LOCUS_ACCUMULATION_CAP 200000 as
#' defaults, and the RawWgsMetrics class name.
#' @param input character (Picard INPUT)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param minimum_mapping_quality integer (Picard MINIMUM_MAPPING_QUALITY)
#' @param minimum_base_quality integer (Picard MINIMUM_BASE_QUALITY)
#' @param coverage_cap integer (Picard COVERAGE_CAP)
#' @param locus_accumulation_cap integer (Picard LOCUS_ACCUMULATION_CAP)
#' @param stop_after integer (Picard STOP_AFTER)
#' @param include_bq_histogram logical (Picard INCLUDE_BQ_HISTOGRAM)
#' @param count_unpaired logical (Picard COUNT_UNPAIRED)
#' @param sample_size integer (Picard SAMPLE_SIZE)
#' @param intervals character (Picard INTERVALS)
#' @param use_fast_algorithm logical (Picard USE_FAST_ALGORITHM)
#' @param read_length integer (Picard READ_LENGTH)
#' @param output character (Picard OUTPUT)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_raw_wgs_metrics <- function(input, reference_sequence, minimum_mapping_quality = NULL, minimum_base_quality = NULL, coverage_cap = NULL, locus_accumulation_cap = NULL, stop_after = NULL, include_bq_histogram = NULL, count_unpaired = NULL, sample_size = NULL, intervals = NULL, use_fast_algorithm = NULL, read_length = NULL, output = NULL, validation_stringency = NULL) {
  .bm_tool("CollectRawWgsMetrics", list(INPUT = input, REFERENCE_SEQUENCE = reference_sequence, MINIMUM_MAPPING_QUALITY = minimum_mapping_quality, MINIMUM_BASE_QUALITY = minimum_base_quality, COVERAGE_CAP = coverage_cap, LOCUS_ACCUMULATION_CAP = locus_accumulation_cap, STOP_AFTER = stop_after, INCLUDE_BQ_HISTOGRAM = include_bq_histogram, COUNT_UNPAIRED = count_unpaired, SAMPLE_SIZE = sample_size, INTERVALS = intervals, USE_FAST_ALGORITHM = use_fast_algorithm, READ_LENGTH = read_length, OUTPUT = output, VALIDATION_STRINGENCY = validation_stringency))
}

#' CollectWgsMetricsWithNonZeroCoverage: two rows, CATEGORY WHOLE_GENOME and
#' NON_ZERO_REGIONS (the zero-depth loci left out), with the WgsMetrics columns.
#' @param input character (Picard INPUT)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param minimum_mapping_quality integer (Picard MINIMUM_MAPPING_QUALITY)
#' @param minimum_base_quality integer (Picard MINIMUM_BASE_QUALITY)
#' @param coverage_cap integer (Picard COVERAGE_CAP)
#' @param locus_accumulation_cap integer (Picard LOCUS_ACCUMULATION_CAP)
#' @param stop_after integer (Picard STOP_AFTER)
#' @param include_bq_histogram logical (Picard INCLUDE_BQ_HISTOGRAM)
#' @param count_unpaired logical (Picard COUNT_UNPAIRED)
#' @param sample_size integer (Picard SAMPLE_SIZE)
#' @param intervals character (Picard INTERVALS)
#' @param use_fast_algorithm logical (Picard USE_FAST_ALGORITHM)
#' @param read_length integer (Picard READ_LENGTH)
#' @param output character (Picard OUTPUT)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_wgs_metrics_with_non_zero_coverage <- function(input, reference_sequence, minimum_mapping_quality = NULL, minimum_base_quality = NULL, coverage_cap = NULL, locus_accumulation_cap = NULL, stop_after = NULL, include_bq_histogram = NULL, count_unpaired = NULL, sample_size = NULL, intervals = NULL, use_fast_algorithm = NULL, read_length = NULL, output = NULL, validation_stringency = NULL) {
  .bm_tool("CollectWgsMetricsWithNonZeroCoverage", list(INPUT = input, REFERENCE_SEQUENCE = reference_sequence, MINIMUM_MAPPING_QUALITY = minimum_mapping_quality, MINIMUM_BASE_QUALITY = minimum_base_quality, COVERAGE_CAP = coverage_cap, LOCUS_ACCUMULATION_CAP = locus_accumulation_cap, STOP_AFTER = stop_after, INCLUDE_BQ_HISTOGRAM = include_bq_histogram, COUNT_UNPAIRED = count_unpaired, SAMPLE_SIZE = sample_size, INTERVALS = intervals, USE_FAST_ALGORITHM = use_fast_algorithm, READ_LENGTH = read_length, OUTPUT = output, VALIDATION_STRINGENCY = validation_stringency))
}

#' BedToIntervalList: one row per interval written (contig, start, end, strand, name);
#' OUTPUT gets the interval list.
#' @param input character (Picard INPUT)
#' @param sequence_dictionary character (Picard SEQUENCE_DICTIONARY)
#' @param sort logical (Picard SORT)
#' @param unique logical (Picard UNIQUE)
#' @param drop_missing_contigs logical (Picard DROP_MISSING_CONTIGS)
#' @param keep_length_zero_intervals logical (Picard KEEP_LENGTH_ZERO_INTERVALS)
#' @param output character (Picard OUTPUT)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
bed_to_interval_list <- function(input, sequence_dictionary, sort = NULL, unique = NULL, drop_missing_contigs = NULL, keep_length_zero_intervals = NULL, output = NULL) {
  .bm_tool("BedToIntervalList", list(INPUT = input, SEQUENCE_DICTIONARY = sequence_dictionary, SORT = sort, UNIQUE = unique, DROP_MISSING_CONTIGS = drop_missing_contigs, KEEP_LENGTH_ZERO_INTERVALS = keep_length_zero_intervals, OUTPUT = output))
}

#' CollectHsMetrics: one row of the 69 HsMetrics columns per accumulation unit; the
#' metrics file adds the coverage and base quality histograms.
#' @param input character (Picard INPUT)
#' @param target_intervals character vector (Picard TARGET_INTERVALS)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param metric_accumulation_level character vector (Picard METRIC_ACCUMULATION_LEVEL)
#' @param per_target_coverage character (Picard PER_TARGET_COVERAGE)
#' @param per_base_coverage character (Picard PER_BASE_COVERAGE)
#' @param near_distance integer (Picard NEAR_DISTANCE)
#' @param minimum_mapping_quality integer (Picard MINIMUM_MAPPING_QUALITY)
#' @param minimum_base_quality integer (Picard MINIMUM_BASE_QUALITY)
#' @param clip_overlapping_reads logical (Picard CLIP_OVERLAPPING_READS)
#' @param include_indels logical (Picard INCLUDE_INDELS)
#' @param coverage_cap integer (Picard COVERAGE_CAP)
#' @param sample_size integer (Picard SAMPLE_SIZE)
#' @param theoretical_sensitivity_output character (Picard THEORETICAL_SENSITIVITY_OUTPUT)
#' @param allele_fraction numeric vector (Picard ALLELE_FRACTION)
#' @param bait_intervals character vector (Picard BAIT_INTERVALS)
#' @param bait_set_name character (Picard BAIT_SET_NAME)
#' @param output character (Picard OUTPUT)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_hs_metrics <- function(input, target_intervals, reference_sequence = NULL, metric_accumulation_level = NULL, per_target_coverage = NULL, per_base_coverage = NULL, near_distance = NULL, minimum_mapping_quality = NULL, minimum_base_quality = NULL, clip_overlapping_reads = NULL, include_indels = NULL, coverage_cap = NULL, sample_size = NULL, theoretical_sensitivity_output = NULL, allele_fraction = NULL, bait_intervals, bait_set_name = NULL, output = NULL, validation_stringency = NULL) {
  .bm_tool("CollectHsMetrics", list(INPUT = input, TARGET_INTERVALS = target_intervals, REFERENCE_SEQUENCE = reference_sequence, METRIC_ACCUMULATION_LEVEL = metric_accumulation_level, PER_TARGET_COVERAGE = per_target_coverage, PER_BASE_COVERAGE = per_base_coverage, NEAR_DISTANCE = near_distance, MINIMUM_MAPPING_QUALITY = minimum_mapping_quality, MINIMUM_BASE_QUALITY = minimum_base_quality, CLIP_OVERLAPPING_READS = clip_overlapping_reads, INCLUDE_INDELS = include_indels, COVERAGE_CAP = coverage_cap, SAMPLE_SIZE = sample_size, THEORETICAL_SENSITIVITY_OUTPUT = theoretical_sensitivity_output, ALLELE_FRACTION = allele_fraction, BAIT_INTERVALS = bait_intervals, BAIT_SET_NAME = bait_set_name, OUTPUT = output, VALIDATION_STRINGENCY = validation_stringency))
}

#' CollectTargetedPcrMetrics: one row of the 62 TargetedPcrMetrics columns per
#' accumulation unit, from the CollectHsMetrics collector with MINIMUM_MAPPING_QUALITY 1,
#' MINIMUM_BASE_QUALITY 0 and CLIP_OVERLAPPING_READS false as defaults.
#' @param input character (Picard INPUT)
#' @param target_intervals character vector (Picard TARGET_INTERVALS)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param metric_accumulation_level character vector (Picard METRIC_ACCUMULATION_LEVEL)
#' @param per_target_coverage character (Picard PER_TARGET_COVERAGE)
#' @param per_base_coverage character (Picard PER_BASE_COVERAGE)
#' @param near_distance integer (Picard NEAR_DISTANCE)
#' @param minimum_mapping_quality integer (Picard MINIMUM_MAPPING_QUALITY)
#' @param minimum_base_quality integer (Picard MINIMUM_BASE_QUALITY)
#' @param clip_overlapping_reads logical (Picard CLIP_OVERLAPPING_READS)
#' @param include_indels logical (Picard INCLUDE_INDELS)
#' @param coverage_cap integer (Picard COVERAGE_CAP)
#' @param sample_size integer (Picard SAMPLE_SIZE)
#' @param theoretical_sensitivity_output character (Picard THEORETICAL_SENSITIVITY_OUTPUT)
#' @param allele_fraction numeric vector (Picard ALLELE_FRACTION)
#' @param amplicon_intervals character (Picard AMPLICON_INTERVALS)
#' @param custom_amplicon_set_name character (Picard CUSTOM_AMPLICON_SET_NAME)
#' @param output character (Picard OUTPUT)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_targeted_pcr_metrics <- function(input, target_intervals, reference_sequence = NULL, metric_accumulation_level = NULL, per_target_coverage = NULL, per_base_coverage = NULL, near_distance = NULL, minimum_mapping_quality = NULL, minimum_base_quality = NULL, clip_overlapping_reads = NULL, include_indels = NULL, coverage_cap = NULL, sample_size = NULL, theoretical_sensitivity_output = NULL, allele_fraction = NULL, amplicon_intervals, custom_amplicon_set_name = NULL, output = NULL, validation_stringency = NULL) {
  .bm_tool("CollectTargetedPcrMetrics", list(INPUT = input, TARGET_INTERVALS = target_intervals, REFERENCE_SEQUENCE = reference_sequence, METRIC_ACCUMULATION_LEVEL = metric_accumulation_level, PER_TARGET_COVERAGE = per_target_coverage, PER_BASE_COVERAGE = per_base_coverage, NEAR_DISTANCE = near_distance, MINIMUM_MAPPING_QUALITY = minimum_mapping_quality, MINIMUM_BASE_QUALITY = minimum_base_quality, CLIP_OVERLAPPING_READS = clip_overlapping_reads, INCLUDE_INDELS = include_indels, COVERAGE_CAP = coverage_cap, SAMPLE_SIZE = sample_size, THEORETICAL_SENSITIVITY_OUTPUT = theoretical_sensitivity_output, ALLELE_FRACTION = allele_fraction, AMPLICON_INTERVALS = amplicon_intervals, CUSTOM_AMPLICON_SET_NAME = custom_amplicon_set_name, OUTPUT = output, VALIDATION_STRINGENCY = validation_stringency))
}

#' CollectRnaSeqMetrics: one row of the 30 RnaSeqMetrics columns per accumulation unit;
#' the metrics file adds the normalized_position histogram, one normalized_coverage column
#' per unit.
#' @param input character (Picard INPUT)
#' @param ref_flat character (Picard REF_FLAT)
#' @param ribosomal_intervals character (Picard RIBOSOMAL_INTERVALS)
#' @param strand_specificity character (Picard STRAND_SPECIFICITY)
#' @param minimum_length integer (Picard MINIMUM_LENGTH)
#' @param ignore_sequence character vector (Picard IGNORE_SEQUENCE)
#' @param rrna_fragment_percentage numeric (Picard RRNA_FRAGMENT_PERCENTAGE)
#' @param metric_accumulation_level character vector (Picard METRIC_ACCUMULATION_LEVEL)
#' @param end_bias_bases integer (Picard END_BIAS_BASES)
#' @param stop_after integer (Picard STOP_AFTER)
#' @param output character (Picard OUTPUT)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @param assume_sorted logical (Picard ASSUME_SORTED)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_rna_seq_metrics <- function(input, ref_flat, ribosomal_intervals = NULL, strand_specificity, minimum_length = NULL, ignore_sequence = NULL, rrna_fragment_percentage = NULL, metric_accumulation_level = NULL, end_bias_bases = NULL, stop_after = NULL, output = NULL, validation_stringency = NULL, assume_sorted = NULL, reference_sequence = NULL) {
  .bm_tool("CollectRnaSeqMetrics", list(INPUT = input, REF_FLAT = ref_flat, RIBOSOMAL_INTERVALS = ribosomal_intervals, STRAND_SPECIFICITY = strand_specificity, MINIMUM_LENGTH = minimum_length, IGNORE_SEQUENCE = ignore_sequence, RRNA_FRAGMENT_PERCENTAGE = rrna_fragment_percentage, METRIC_ACCUMULATION_LEVEL = metric_accumulation_level, END_BIAS_BASES = end_bias_bases, STOP_AFTER = stop_after, OUTPUT = output, VALIDATION_STRINGENCY = validation_stringency, ASSUME_SORTED = assume_sorted, REFERENCE_SEQUENCE = reference_sequence))
}

#' CollectVariantCallingMetrics: the input is a VCF (plain or bgzip). OUTPUT is a prefix:
#' PREFIX.variant_calling_summary_metrics and PREFIX.variant_calling_detail_metrics;
#' Python returns one row per file: file and rows.
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param dbsnp character (Picard DBSNP)
#' @param target_intervals character (Picard TARGET_INTERVALS)
#' @param sequence_dictionary character (Picard SEQUENCE_DICTIONARY)
#' @param gvcf_input logical (Picard GVCF_INPUT)
#' @param thread_count integer (Picard THREAD_COUNT)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_variant_calling_metrics <- function(input, output, dbsnp, target_intervals = NULL, sequence_dictionary = NULL, gvcf_input = NULL, thread_count = NULL) {
  .bm_tool("CollectVariantCallingMetrics", list(INPUT = input, OUTPUT = output, DBSNP = dbsnp, TARGET_INTERVALS = target_intervals, SEQUENCE_DICTIONARY = sequence_dictionary, GVCF_INPUT = gvcf_input, THREAD_COUNT = thread_count))
}

#' AccumulateVariantCallingMetrics: the prefixes of CollectVariantCallingMetrics shards
#' merged as Picard merges them; OUTPUT is the prefix of the two files. Python returns one
#' row per file: file and rows.
#' @param input character vector (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
accumulate_variant_calling_metrics <- function(input, output) {
  .bm_tool("AccumulateVariantCallingMetrics", list(INPUT = input, OUTPUT = output))
}

#' GenotypeConcordance: the truth and call VCFs compared by position. OUTPUT is a prefix:
#' PREFIX.genotype_concordance_summary_metrics, _detail_metrics and _contingency_metrics;
#' Python returns one row per file: file and rows.
#' @param truth_vcf character (Picard TRUTH_VCF)
#' @param call_vcf character (Picard CALL_VCF)
#' @param output character (Picard OUTPUT)
#' @param truth_sample character (Picard TRUTH_SAMPLE)
#' @param call_sample character (Picard CALL_SAMPLE)
#' @param intervals character vector (Picard INTERVALS)
#' @param intersect_intervals logical (Picard INTERSECT_INTERVALS)
#' @param min_gq integer (Picard MIN_GQ)
#' @param min_dp integer (Picard MIN_DP)
#' @param output_all_rows logical (Picard OUTPUT_ALL_ROWS)
#' @param use_vcf_index logical (Picard USE_VCF_INDEX)
#' @param missing_sites_hom_ref logical (Picard MISSING_SITES_HOM_REF)
#' @param ignore_filter_status logical (Picard IGNORE_FILTER_STATUS)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
genotype_concordance <- function(truth_vcf, call_vcf, output, truth_sample = NULL, call_sample = NULL, intervals = NULL, intersect_intervals = NULL, min_gq = NULL, min_dp = NULL, output_all_rows = NULL, use_vcf_index = NULL, missing_sites_hom_ref = NULL, ignore_filter_status = NULL) {
  .bm_tool("GenotypeConcordance", list(TRUTH_VCF = truth_vcf, CALL_VCF = call_vcf, OUTPUT = output, TRUTH_SAMPLE = truth_sample, CALL_SAMPLE = call_sample, INTERVALS = intervals, INTERSECT_INTERVALS = intersect_intervals, MIN_GQ = min_gq, MIN_DP = min_dp, OUTPUT_ALL_ROWS = output_all_rows, USE_VCF_INDEX = use_vcf_index, MISSING_SITES_HOM_REF = missing_sites_hom_ref, IGNORE_FILTER_STATUS = ignore_filter_status))
}

#' CompareMetrics: one row per difference Picard reports between two metrics files: KEY,
#' METRIC, VALUE1 and VALUE2 for a value, DIFFERENCE (the line Picard logs) for every one;
#' no row when the files are equal. The command line exits 1 when they are not.
#' @param input character vector (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param output_table character (Picard OUTPUT_TABLE)
#' @param metrics_to_ignore character vector (Picard METRICS_TO_IGNORE)
#' @param metrics_not_required character vector (Picard METRICS_NOT_REQUIRED)
#' @param metric_allowable_relative_change character vector (Picard METRIC_ALLOWABLE_RELATIVE_CHANGE)
#' @param ignore_histogram_differences logical (Picard IGNORE_HISTOGRAM_DIFFERENCES)
#' @param key character vector (Picard KEY)
#' @param verbosity character (Picard VERBOSITY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
compare_metrics <- function(input, output = NULL, output_table = NULL, metrics_to_ignore = NULL, metrics_not_required = NULL, metric_allowable_relative_change = NULL, ignore_histogram_differences = NULL, key = NULL, verbosity = NULL) {
  .bm_tool("CompareMetrics", list(INPUT = input, OUTPUT = output, OUTPUT_TABLE = output_table, METRICS_TO_IGNORE = metrics_to_ignore, METRICS_NOT_REQUIRED = metrics_not_required, METRIC_ALLOWABLE_RELATIVE_CHANGE = metric_allowable_relative_change, IGNORE_HISTOGRAM_DIFFERENCES = ignore_histogram_differences, KEY = key, VERBOSITY = verbosity))
}

#' CreateSequenceDictionary: one row per FASTA sequence (name, length, md5, assembly, uri,
#' species, alternate_names); OUTPUT gets the .dict.
#' @param reference character (Picard REFERENCE)
#' @param genome_assembly character (Picard GENOME_ASSEMBLY)
#' @param uri character (Picard URI)
#' @param species character (Picard SPECIES)
#' @param truncate_names_at_whitespace logical (Picard TRUNCATE_NAMES_AT_WHITESPACE)
#' @param num_sequences integer (Picard NUM_SEQUENCES)
#' @param alt_names character (Picard ALT_NAMES)
#' @param create_md5_file logical (Picard CREATE_MD5_FILE)
#' @param output character (Picard OUTPUT)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
create_sequence_dictionary <- function(reference, genome_assembly = NULL, uri = NULL, species = NULL, truncate_names_at_whitespace = NULL, num_sequences = NULL, alt_names = NULL, create_md5_file = NULL, output = NULL) {
  .bm_tool("CreateSequenceDictionary", list(REFERENCE = reference, GENOME_ASSEMBLY = genome_assembly, URI = uri, SPECIES = species, TRUNCATE_NAMES_AT_WHITESPACE = truncate_names_at_whitespace, NUM_SEQUENCES = num_sequences, ALT_NAMES = alt_names, CREATE_MD5_FILE = create_md5_file, OUTPUT = output))
}

#' MarkDuplicates: one row per library (DuplicationMetrics) plus the set_size histograms;
#' OUTPUT gets every record with the duplicate flag set or cleared, METRICS_FILE the
#' metrics.
#' @param input character vector (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param metrics_file character (Picard METRICS_FILE)
#' @param remove_duplicates logical (Picard REMOVE_DUPLICATES)
#' @param remove_sequencing_duplicates logical (Picard REMOVE_SEQUENCING_DUPLICATES)
#' @param assume_sorted logical (Picard ASSUME_SORTED)
#' @param assume_sort_order character (Picard ASSUME_SORT_ORDER)
#' @param duplicate_scoring_strategy character (Picard DUPLICATE_SCORING_STRATEGY)
#' @param program_record_id character (Picard PROGRAM_RECORD_ID)
#' @param program_group_version character (Picard PROGRAM_GROUP_VERSION)
#' @param program_group_command_line character (Picard PROGRAM_GROUP_COMMAND_LINE)
#' @param program_group_name character (Picard PROGRAM_GROUP_NAME)
#' @param add_pg_tag_to_reads logical (Picard ADD_PG_TAG_TO_READS)
#' @param comment character vector (Picard COMMENT)
#' @param barcode_tag character (Picard BARCODE_TAG)
#' @param read_one_barcode_tag character (Picard READ_ONE_BARCODE_TAG)
#' @param read_two_barcode_tag character (Picard READ_TWO_BARCODE_TAG)
#' @param tag_duplicate_set_members logical (Picard TAG_DUPLICATE_SET_MEMBERS)
#' @param tagging_policy character (Picard TAGGING_POLICY)
#' @param clear_dt logical (Picard CLEAR_DT)
#' @param duplex_umi logical (Picard DUPLEX_UMI)
#' @param molecular_identifier_tag character (Picard MOLECULAR_IDENTIFIER_TAG)
#' @param read_name_regex character (Picard READ_NAME_REGEX)
#' @param optical_duplicate_pixel_distance integer (Picard OPTICAL_DUPLICATE_PIXEL_DISTANCE)
#' @param max_optical_duplicate_set_size integer (Picard MAX_OPTICAL_DUPLICATE_SET_SIZE)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param create_md5_file logical (Picard CREATE_MD5_FILE)
#' @param tmp_dir character vector (Picard TMP_DIR)
#' @param max_records_in_ram integer (Picard MAX_RECORDS_IN_RAM)
#' @param flow_mode logical (Picard FLOW_MODE)
#' @param flow_dup_strategy character (Picard FLOW_DUP_STRATEGY)
#' @param flow_effective_quality_threshold integer (Picard FLOW_EFFECTIVE_QUALITY_THRESHOLD)
#' @param flow_q_is_known_end logical (Picard FLOW_Q_IS_KNOWN_END)
#' @param flow_skip_first_n_flows integer (Picard FLOW_SKIP_FIRST_N_FLOWS)
#' @param flow_unpaired_end_uncertainty integer (Picard FLOW_UNPAIRED_END_UNCERTAINTY)
#' @param flow_unpaired_start_uncertainty integer (Picard FLOW_UNPAIRED_START_UNCERTAINTY)
#' @param flow_use_end_in_unpaired_reads logical (Picard FLOW_USE_END_IN_UNPAIRED_READS)
#' @param flow_use_unpaired_clipped_end logical (Picard FLOW_USE_UNPAIRED_CLIPPED_END)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
mark_duplicates <- function(input, output, metrics_file, remove_duplicates = NULL, remove_sequencing_duplicates = NULL, assume_sorted = NULL, assume_sort_order = NULL, duplicate_scoring_strategy = NULL, program_record_id = NULL, program_group_version = NULL, program_group_command_line = NULL, program_group_name = NULL, add_pg_tag_to_reads = NULL, comment = NULL, barcode_tag = NULL, read_one_barcode_tag = NULL, read_two_barcode_tag = NULL, tag_duplicate_set_members = NULL, tagging_policy = NULL, clear_dt = NULL, duplex_umi = NULL, molecular_identifier_tag = NULL, read_name_regex = NULL, optical_duplicate_pixel_distance = NULL, max_optical_duplicate_set_size = NULL, compression_level = NULL, create_index = NULL, create_md5_file = NULL, tmp_dir = NULL, max_records_in_ram = NULL, flow_mode = NULL, flow_dup_strategy = NULL, flow_effective_quality_threshold = NULL, flow_q_is_known_end = NULL, flow_skip_first_n_flows = NULL, flow_unpaired_end_uncertainty = NULL, flow_unpaired_start_uncertainty = NULL, flow_use_end_in_unpaired_reads = NULL, flow_use_unpaired_clipped_end = NULL, reference_sequence = NULL, validation_stringency = NULL) {
  .bm_tool("MarkDuplicates", list(INPUT = input, OUTPUT = output, METRICS_FILE = metrics_file, REMOVE_DUPLICATES = remove_duplicates, REMOVE_SEQUENCING_DUPLICATES = remove_sequencing_duplicates, ASSUME_SORTED = assume_sorted, ASSUME_SORT_ORDER = assume_sort_order, DUPLICATE_SCORING_STRATEGY = duplicate_scoring_strategy, PROGRAM_RECORD_ID = program_record_id, PROGRAM_GROUP_VERSION = program_group_version, PROGRAM_GROUP_COMMAND_LINE = program_group_command_line, PROGRAM_GROUP_NAME = program_group_name, ADD_PG_TAG_TO_READS = add_pg_tag_to_reads, COMMENT = comment, BARCODE_TAG = barcode_tag, READ_ONE_BARCODE_TAG = read_one_barcode_tag, READ_TWO_BARCODE_TAG = read_two_barcode_tag, TAG_DUPLICATE_SET_MEMBERS = tag_duplicate_set_members, TAGGING_POLICY = tagging_policy, CLEAR_DT = clear_dt, DUPLEX_UMI = duplex_umi, MOLECULAR_IDENTIFIER_TAG = molecular_identifier_tag, READ_NAME_REGEX = read_name_regex, OPTICAL_DUPLICATE_PIXEL_DISTANCE = optical_duplicate_pixel_distance, MAX_OPTICAL_DUPLICATE_SET_SIZE = max_optical_duplicate_set_size, COMPRESSION_LEVEL = compression_level, CREATE_INDEX = create_index, CREATE_MD5_FILE = create_md5_file, TMP_DIR = tmp_dir, MAX_RECORDS_IN_RAM = max_records_in_ram, FLOW_MODE = flow_mode, FLOW_DUP_STRATEGY = flow_dup_strategy, FLOW_EFFECTIVE_QUALITY_THRESHOLD = flow_effective_quality_threshold, FLOW_Q_IS_KNOWN_END = flow_q_is_known_end, FLOW_SKIP_FIRST_N_FLOWS = flow_skip_first_n_flows, FLOW_UNPAIRED_END_UNCERTAINTY = flow_unpaired_end_uncertainty, FLOW_UNPAIRED_START_UNCERTAINTY = flow_unpaired_start_uncertainty, FLOW_USE_END_IN_UNPAIRED_READS = flow_use_end_in_unpaired_reads, FLOW_USE_UNPAIRED_CLIPPED_END = flow_use_unpaired_clipped_end, REFERENCE_SEQUENCE = reference_sequence, VALIDATION_STRINGENCY = validation_stringency))
}

#' CollectSequencingArtifactMetrics: OUTPUT is a prefix:
#' PREFIX.pre_adapter_detail_metrics, .pre_adapter_summary_metrics,
#' .bait_bias_detail_metrics, .bait_bias_summary_metrics and .error_summary_metrics (plus
#' FILE_EXTENSION); Python returns one row per file: file and rows.
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param intervals character (Picard INTERVALS)
#' @param db_snp character (Picard DB_SNP)
#' @param minimum_quality_score integer (Picard MINIMUM_QUALITY_SCORE)
#' @param minimum_mapping_quality integer (Picard MINIMUM_MAPPING_QUALITY)
#' @param minimum_insert_size integer (Picard MINIMUM_INSERT_SIZE)
#' @param maximum_insert_size integer (Picard MAXIMUM_INSERT_SIZE)
#' @param include_unpaired logical (Picard INCLUDE_UNPAIRED)
#' @param include_duplicates logical (Picard INCLUDE_DUPLICATES)
#' @param include_non_pf_reads logical (Picard INCLUDE_NON_PF_READS)
#' @param tandem_reads logical (Picard TANDEM_READS)
#' @param use_oq logical (Picard USE_OQ)
#' @param context_size integer (Picard CONTEXT_SIZE)
#' @param contexts_to_print character vector (Picard CONTEXTS_TO_PRINT)
#' @param file_extension character (Picard FILE_EXTENSION)
#' @param stop_after integer (Picard STOP_AFTER)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @param assume_sorted logical (Picard ASSUME_SORTED)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_sequencing_artifact_metrics <- function(input, output, reference_sequence, intervals = NULL, db_snp = NULL, minimum_quality_score = NULL, minimum_mapping_quality = NULL, minimum_insert_size = NULL, maximum_insert_size = NULL, include_unpaired = NULL, include_duplicates = NULL, include_non_pf_reads = NULL, tandem_reads = NULL, use_oq = NULL, context_size = NULL, contexts_to_print = NULL, file_extension = NULL, stop_after = NULL, validation_stringency = NULL, assume_sorted = NULL) {
  .bm_tool("CollectSequencingArtifactMetrics", list(INPUT = input, OUTPUT = output, REFERENCE_SEQUENCE = reference_sequence, INTERVALS = intervals, DB_SNP = db_snp, MINIMUM_QUALITY_SCORE = minimum_quality_score, MINIMUM_MAPPING_QUALITY = minimum_mapping_quality, MINIMUM_INSERT_SIZE = minimum_insert_size, MAXIMUM_INSERT_SIZE = maximum_insert_size, INCLUDE_UNPAIRED = include_unpaired, INCLUDE_DUPLICATES = include_duplicates, INCLUDE_NON_PF_READS = include_non_pf_reads, TANDEM_READS = tandem_reads, USE_OQ = use_oq, CONTEXT_SIZE = context_size, CONTEXTS_TO_PRINT = contexts_to_print, FILE_EXTENSION = file_extension, STOP_AFTER = stop_after, VALIDATION_STRINGENCY = validation_stringency, ASSUME_SORTED = assume_sorted))
}

#' ConvertSequencingArtifactToOxoG: one CpcgMetrics row per library and C-centred context,
#' read from the CollectSequencingArtifactMetrics detail files of INPUT_BASE; the file is
#' OUTPUT_BASE.oxog_metrics. Python returns one row per file: file and rows.
#' @param output character (Picard OUTPUT_BASE)
#' @param input_base character (Picard INPUT_BASE)
#' @param pre_adapter_in character (Picard PRE_ADAPTER_IN)
#' @param bait_bias_in character (Picard BAIT_BIAS_IN)
#' @param oxog_out character (Picard OXOG_OUT)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
convert_sequencing_artifact_to_oxo_g <- function(output = NULL, input_base = NULL, pre_adapter_in = NULL, bait_bias_in = NULL, oxog_out = NULL) {
  .bm_tool("ConvertSequencingArtifactToOxoG", list(OUTPUT_BASE = output, INPUT_BASE = input_base, PRE_ADAPTER_IN = pre_adapter_in, BAIT_BIAS_IN = bait_bias_in, OXOG_OUT = oxog_out))
}

#' CollectOxoGMetrics: one CpcgMetrics row per sequence context and library: reference and
#' alternate base counts at C and G sites split by read and strand, the oxidation error
#' rate and its Phred score.
#' @param input character (Picard INPUT)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param intervals character (Picard INTERVALS)
#' @param db_snp character (Picard DB_SNP)
#' @param minimum_quality_score integer (Picard MINIMUM_QUALITY_SCORE)
#' @param minimum_mapping_quality integer (Picard MINIMUM_MAPPING_QUALITY)
#' @param minimum_insert_size integer (Picard MINIMUM_INSERT_SIZE)
#' @param maximum_insert_size integer (Picard MAXIMUM_INSERT_SIZE)
#' @param include_non_pf_reads logical (Picard INCLUDE_NON_PF_READS)
#' @param use_oq logical (Picard USE_OQ)
#' @param context_size integer (Picard CONTEXT_SIZE)
#' @param contexts character vector (Picard CONTEXTS)
#' @param stop_after integer (Picard STOP_AFTER)
#' @param output character (Picard OUTPUT)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_oxo_g_metrics <- function(input, reference_sequence, intervals = NULL, db_snp = NULL, minimum_quality_score = NULL, minimum_mapping_quality = NULL, minimum_insert_size = NULL, maximum_insert_size = NULL, include_non_pf_reads = NULL, use_oq = NULL, context_size = NULL, contexts = NULL, stop_after = NULL, output = NULL, validation_stringency = NULL) {
  .bm_tool("CollectOxoGMetrics", list(INPUT = input, REFERENCE_SEQUENCE = reference_sequence, INTERVALS = intervals, DB_SNP = db_snp, MINIMUM_QUALITY_SCORE = minimum_quality_score, MINIMUM_MAPPING_QUALITY = minimum_mapping_quality, MINIMUM_INSERT_SIZE = minimum_insert_size, MAXIMUM_INSERT_SIZE = maximum_insert_size, INCLUDE_NON_PF_READS = include_non_pf_reads, USE_OQ = use_oq, CONTEXT_SIZE = context_size, CONTEXTS = contexts, STOP_AFTER = stop_after, OUTPUT = output, VALIDATION_STRINGENCY = validation_stringency))
}

#' CollectCoverageGaps: one row of the 10 CoverageGapMetrics columns: the target bases
#' under MIN_DEPTH as maximal runs, with the depth CollectHsMetrics writes per base; the
#' metrics file adds a histogram of gap lengths, and GAPS_FILE a BED of the gaps. Not a
#' Picard tool (docs/06).
#' @param input character (Picard INPUT)
#' @param target_intervals character vector (Picard TARGET_INTERVALS)
#' @param gaps_file character (Picard GAPS_FILE)
#' @param min_depth integer (Picard MIN_DEPTH)
#' @param minimum_mapping_quality integer (Picard MINIMUM_MAPPING_QUALITY)
#' @param minimum_base_quality integer (Picard MINIMUM_BASE_QUALITY)
#' @param clip_overlapping_reads logical (Picard CLIP_OVERLAPPING_READS)
#' @param include_indels logical (Picard INCLUDE_INDELS)
#' @param count_unpaired logical (Picard COUNT_UNPAIRED)
#' @param stop_after integer (Picard STOP_AFTER)
#' @param output character (Picard OUTPUT)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @param assume_sorted logical (Picard ASSUME_SORTED)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_coverage_gaps <- function(input, target_intervals, gaps_file = NULL, min_depth = NULL, minimum_mapping_quality = NULL, minimum_base_quality = NULL, clip_overlapping_reads = NULL, include_indels = NULL, count_unpaired = NULL, stop_after = NULL, output = NULL, validation_stringency = NULL, assume_sorted = NULL, reference_sequence = NULL) {
  .bm_tool("CollectCoverageGaps", list(INPUT = input, TARGET_INTERVALS = target_intervals, GAPS_FILE = gaps_file, MIN_DEPTH = min_depth, MINIMUM_MAPPING_QUALITY = minimum_mapping_quality, MINIMUM_BASE_QUALITY = minimum_base_quality, CLIP_OVERLAPPING_READS = clip_overlapping_reads, INCLUDE_INDELS = include_indels, COUNT_UNPAIRED = count_unpaired, STOP_AFTER = stop_after, OUTPUT = output, VALIDATION_STRINGENCY = validation_stringency, ASSUME_SORTED = assume_sorted, REFERENCE_SEQUENCE = reference_sequence))
}

#' CollectSexCheckMetrics: one row of the 12 SexCheckMetrics columns: reads per base on
#' the X contig, the Y contig and the autosomes, their ratios, the sex they imply (FEMALE,
#' MALE or UNKNOWN) and whether it matches EXPECTED_SEX. Not a Picard tool (docs/06).
#' @param input character (Picard INPUT)
#' @param expected_sex character (Picard EXPECTED_SEX)
#' @param minimum_mapping_quality integer (Picard MINIMUM_MAPPING_QUALITY)
#' @param target_intervals character vector (Picard TARGET_INTERVALS)
#' @param x_contig character (Picard X_CONTIG)
#' @param y_contig character (Picard Y_CONTIG)
#' @param autosomes character vector (Picard AUTOSOMES)
#' @param stop_after integer (Picard STOP_AFTER)
#' @param output character (Picard OUTPUT)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @param assume_sorted logical (Picard ASSUME_SORTED)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_sex_check_metrics <- function(input, expected_sex = NULL, minimum_mapping_quality = NULL, target_intervals = NULL, x_contig = NULL, y_contig = NULL, autosomes = NULL, stop_after = NULL, output = NULL, validation_stringency = NULL, assume_sorted = NULL, reference_sequence = NULL) {
  .bm_tool("CollectSexCheckMetrics", list(INPUT = input, EXPECTED_SEX = expected_sex, MINIMUM_MAPPING_QUALITY = minimum_mapping_quality, TARGET_INTERVALS = target_intervals, X_CONTIG = x_contig, Y_CONTIG = y_contig, AUTOSOMES = autosomes, STOP_AFTER = stop_after, OUTPUT = output, VALIDATION_STRINGENCY = validation_stringency, ASSUME_SORTED = assume_sorted, REFERENCE_SEQUENCE = reference_sequence))
}

#' BamIndexStats: one row per reference of the BAM header (reference, length, aligned,
#' unaligned) read from the .bai or .csi beside INPUT, then a * row whose unaligned count
#' is the NoCoordinateCount; the command prints the text Picard prints.
#' @param input character (Picard INPUT)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
bam_index_stats <- function(input, validation_stringency = NULL, reference_sequence = NULL) {
  .bm_tool("BamIndexStats", list(INPUT = input, VALIDATION_STRINGENCY = validation_stringency, REFERENCE_SEQUENCE = reference_sequence))
}

#' CheckDuplicateMarking: one row per record whose duplicate flag differs from the first
#' record of its queryname (read_name, contig, start); no row when every queryname agrees.
#' OUTPUT gets the queryname of each such record, one per line. The command line exits 1
#' when any is found.
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param mode character (Picard MODE)
#' @param verbosity character (Picard VERBOSITY)
#' @param tmp_dir character vector (Picard TMP_DIR)
#' @param max_records_in_ram integer (Picard MAX_RECORDS_IN_RAM)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
check_duplicate_marking <- function(input, output = NULL, mode = NULL, verbosity = NULL, tmp_dir = NULL, max_records_in_ram = NULL, validation_stringency = NULL, reference_sequence = NULL) {
  .bm_tool("CheckDuplicateMarking", list(INPUT = input, OUTPUT = output, MODE = mode, VERBOSITY = verbosity, TMP_DIR = tmp_dir, MAX_RECORDS_IN_RAM = max_records_in_ram, VALIDATION_STRINGENCY = validation_stringency, REFERENCE_SEQUENCE = reference_sequence))
}

#' CollectJumpingLibraryMetrics: one row over every input: outward-facing (jump) and
#' inward-facing (non-jump) pairs with their duplicate fraction, library size and insert
#' size mean and SD, chimeric pairs, fragments and the three fractions; the inputs may be
#' several coordinate-sorted BAMs, read in turn.
#' @param input character vector (Picard INPUT)
#' @param minimum_mapping_quality integer (Picard MINIMUM_MAPPING_QUALITY)
#' @param tail_limit integer (Picard TAIL_LIMIT)
#' @param chimera_kb_min integer (Picard CHIMERA_KB_MIN)
#' @param output character (Picard OUTPUT)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_jumping_library_metrics <- function(input, minimum_mapping_quality = NULL, tail_limit = NULL, chimera_kb_min = NULL, output = NULL, validation_stringency = NULL, reference_sequence = NULL) {
  .bm_tool("CollectJumpingLibraryMetrics", list(INPUT = input, MINIMUM_MAPPING_QUALITY = minimum_mapping_quality, TAIL_LIMIT = tail_limit, CHIMERA_KB_MIN = chimera_kb_min, OUTPUT = output, VALIDATION_STRINGENCY = validation_stringency, REFERENCE_SEQUENCE = reference_sequence))
}

#' FifoBuffer: standard input copied to standard output through a memory buffer of
#' BUFFER_SIZE bytes, so a producer and a consumer that work in bursts do not wait for
#' each other. A command only: it returns no rows, and the Python function raises
#' UsageError, because a Python call has no pipe to buffer.
#' @param buffer_size integer (Picard BUFFER_SIZE)
#' @param io_size integer (Picard IO_SIZE)
#' @param debug_frequency integer (Picard DEBUG_FREQUENCY)
#' @param name character (Picard NAME)
#' @param verbosity character (Picard VERBOSITY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
fifo_buffer <- function(buffer_size = NULL, io_size = NULL, debug_frequency = NULL, name = NULL, verbosity = NULL) {
  .bm_tool("FifoBuffer", list(BUFFER_SIZE = buffer_size, IO_SIZE = io_size, DEBUG_FREQUENCY = debug_frequency, NAME = name, VERBOSITY = verbosity))
}

#' ViewSam: the header and each record of a SAM, BAM or CRAM as SAM text, as htsjdk writes
#' it; one row per record, the 11 SAM fields and the tags.
#' @param input character (Picard INPUT)
#' @param alignment_status character (Picard ALIGNMENT_STATUS)
#' @param pf_status character (Picard PF_STATUS)
#' @param header_only logical (Picard HEADER_ONLY)
#' @param records_only logical (Picard RECORDS_ONLY)
#' @param interval_list character (Picard INTERVAL_LIST)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
view_sam <- function(input, alignment_status = NULL, pf_status = NULL, header_only = NULL, records_only = NULL, interval_list = NULL, validation_stringency = NULL, reference_sequence = NULL) {
  .bm_tool("ViewSam", list(INPUT = input, ALIGNMENT_STATUS = alignment_status, PF_STATUS = pf_status, HEADER_ONLY = header_only, RECORDS_ONLY = records_only, INTERVAL_LIST = interval_list, VALIDATION_STRINGENCY = validation_stringency, REFERENCE_SEQUENCE = reference_sequence))
}

#' SortSam: no rows; OUTPUT gets every record in SORT_ORDER (queryname, coordinate or
#' duplicate) under the input header with SO set: a BAM, SAM text for a name ending in
#' .sam, or a CRAM (with REFERENCE_SEQUENCE) for one ending in .cram.
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param sort_order character (Picard SORT_ORDER)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param create_md5_file logical (Picard CREATE_MD5_FILE)
#' @param max_records_in_ram integer (Picard MAX_RECORDS_IN_RAM)
#' @param tmp_dir character vector (Picard TMP_DIR)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
sort_sam <- function(input, output, sort_order, compression_level = NULL, create_index = NULL, create_md5_file = NULL, max_records_in_ram = NULL, tmp_dir = NULL, reference_sequence = NULL, validation_stringency = NULL) {
  .bm_tool("SortSam", list(INPUT = input, OUTPUT = output, SORT_ORDER = sort_order, COMPRESSION_LEVEL = compression_level, CREATE_INDEX = create_index, CREATE_MD5_FILE = create_md5_file, MAX_RECORDS_IN_RAM = max_records_in_ram, TMP_DIR = tmp_dir, REFERENCE_SEQUENCE = reference_sequence, VALIDATION_STRINGENCY = validation_stringency))
}

#' BuildBamIndex: writes the .bai of a coordinate-sorted BAM, byte for byte the index
#' Picard writes for the same file: to OUTPUT, or beside INPUT as x.bai for x.bam (the
#' BuildBamIndex command without OUTPUT writes that name into the current directory, as
#' Picard does). Returns one row per reference of the header (reference, length, aligned,
#' unaligned), then a * row whose unaligned count is the records without a coordinate.
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
build_bam_index <- function(input, output = NULL) {
  .bm_tool("BuildBamIndex", list(INPUT = input, OUTPUT = output))
}

#' CollectMtCopyNumberMetrics: one row of the 12 MtCopyNumberMetrics columns per
#' accumulation unit: mean depth over the mitochondrial contig and over the autosomes from
#' aligned bases, and MT_COPY_NUMBER, 2 x their ratio. Not a Picard tool (docs/06).
#' @param input character (Picard INPUT)
#' @param mt_contig character (Picard MT_CONTIG)
#' @param autosomes character vector (Picard AUTOSOMES)
#' @param minimum_mapping_quality integer (Picard MINIMUM_MAPPING_QUALITY)
#' @param minimum_base_quality integer (Picard MINIMUM_BASE_QUALITY)
#' @param target_intervals character vector (Picard TARGET_INTERVALS)
#' @param exclude_intervals character vector (Picard EXCLUDE_INTERVALS)
#' @param metric_accumulation_level character vector (Picard METRIC_ACCUMULATION_LEVEL)
#' @param stop_after integer (Picard STOP_AFTER)
#' @param output character (Picard OUTPUT)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @param assume_sorted logical (Picard ASSUME_SORTED)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_mt_copy_number_metrics <- function(input, mt_contig = NULL, autosomes = NULL, minimum_mapping_quality = NULL, minimum_base_quality = NULL, target_intervals = NULL, exclude_intervals = NULL, metric_accumulation_level = NULL, stop_after = NULL, output = NULL, validation_stringency = NULL, assume_sorted = NULL, reference_sequence = NULL) {
  .bm_tool("CollectMtCopyNumberMetrics", list(INPUT = input, MT_CONTIG = mt_contig, AUTOSOMES = autosomes, MINIMUM_MAPPING_QUALITY = minimum_mapping_quality, MINIMUM_BASE_QUALITY = minimum_base_quality, TARGET_INTERVALS = target_intervals, EXCLUDE_INTERVALS = exclude_intervals, METRIC_ACCUMULATION_LEVEL = metric_accumulation_level, STOP_AFTER = stop_after, OUTPUT = output, VALIDATION_STRINGENCY = validation_stringency, ASSUME_SORTED = assume_sorted, REFERENCE_SEQUENCE = reference_sequence))
}

#' CollectExonCoverageMetrics: one ExonCoverageMetrics row per exon of each selected
#' transcript: mean, median, minimum and maximum depth and the bases and fraction at or
#' above each MIN_DEPTH, with the depth CollectHsMetrics writes per base; SUMMARY_OUTPUT
#' adds one GeneCoverageMetrics row per gene and per transcript. Not a Picard tool
#' (docs/07 W07).
#' @param input character (Picard INPUT)
#' @param annotation character (Picard ANNOTATION)
#' @param gene character vector (Picard GENE)
#' @param gene_list character (Picard GENE_LIST)
#' @param transcript character vector (Picard TRANSCRIPT)
#' @param canonical logical (Picard CANONICAL)
#' @param feature character (Picard FEATURE)
#' @param min_depth integer vector (Picard MIN_DEPTH)
#' @param summary_output character (Picard SUMMARY_OUTPUT)
#' @param minimum_mapping_quality integer (Picard MINIMUM_MAPPING_QUALITY)
#' @param minimum_base_quality integer (Picard MINIMUM_BASE_QUALITY)
#' @param clip_overlapping_reads logical (Picard CLIP_OVERLAPPING_READS)
#' @param include_indels logical (Picard INCLUDE_INDELS)
#' @param stop_after integer (Picard STOP_AFTER)
#' @param output character (Picard OUTPUT)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @param assume_sorted logical (Picard ASSUME_SORTED)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_exon_coverage_metrics <- function(input, annotation, gene = NULL, gene_list = NULL, transcript = NULL, canonical = NULL, feature = NULL, min_depth = NULL, summary_output = NULL, minimum_mapping_quality = NULL, minimum_base_quality = NULL, clip_overlapping_reads = NULL, include_indels = NULL, stop_after = NULL, output = NULL, validation_stringency = NULL, assume_sorted = NULL, reference_sequence = NULL) {
  .bm_tool("CollectExonCoverageMetrics", list(INPUT = input, ANNOTATION = annotation, GENE = gene, GENE_LIST = gene_list, TRANSCRIPT = transcript, CANONICAL = canonical, FEATURE = feature, MIN_DEPTH = min_depth, SUMMARY_OUTPUT = summary_output, MINIMUM_MAPPING_QUALITY = minimum_mapping_quality, MINIMUM_BASE_QUALITY = minimum_base_quality, CLIP_OVERLAPPING_READS = clip_overlapping_reads, INCLUDE_INDELS = include_indels, STOP_AFTER = stop_after, OUTPUT = output, VALIDATION_STRINGENCY = validation_stringency, ASSUME_SORTED = assume_sorted, REFERENCE_SEQUENCE = reference_sequence))
}

#' CollectAdapterContentMetrics: one row of the 12 AdapterContentMetrics columns per
#' adapter, read end and accumulation unit (reads, reads with the adapter's first
#' ADAPTER_KMER bases, their mean start, PAIR_READ_THROUGH from TLEN), and a by-cycle
#' histogram of the cumulative percent of reads with the adapter, as FastQC's Adapter
#' Content module. Not a Picard tool (docs/06).
#' @param input character (Picard INPUT)
#' @param adapter_sequence character vector (Picard ADAPTER_SEQUENCE)
#' @param adapter_kmer integer (Picard ADAPTER_KMER)
#' @param pf_reads_only logical (Picard PF_READS_ONLY)
#' @param include_duplicates logical (Picard INCLUDE_DUPLICATES)
#' @param metric_accumulation_level character vector (Picard METRIC_ACCUMULATION_LEVEL)
#' @param stop_after integer (Picard STOP_AFTER)
#' @param output character (Picard OUTPUT)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @param assume_sorted logical (Picard ASSUME_SORTED)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_adapter_content_metrics <- function(input, adapter_sequence = NULL, adapter_kmer = NULL, pf_reads_only = NULL, include_duplicates = NULL, metric_accumulation_level = NULL, stop_after = NULL, output = NULL, validation_stringency = NULL, assume_sorted = NULL, reference_sequence = NULL) {
  .bm_tool("CollectAdapterContentMetrics", list(INPUT = input, ADAPTER_SEQUENCE = adapter_sequence, ADAPTER_KMER = adapter_kmer, PF_READS_ONLY = pf_reads_only, INCLUDE_DUPLICATES = include_duplicates, METRIC_ACCUMULATION_LEVEL = metric_accumulation_level, STOP_AFTER = stop_after, OUTPUT = output, VALIDATION_STRINGENCY = validation_stringency, ASSUME_SORTED = assume_sorted, REFERENCE_SEQUENCE = reference_sequence))
}

#' CollectDuplicateByTileMetrics: one DuplicateByTileMetrics row per flowcell lane and
#' tile from the read names, one per lane, one for names without a tile and one for all:
#' reads, pairs and duplicates from the duplicate flags in the file, optical duplicates
#' from MarkDuplicates' DT:Z:SQ tags, and TILE_OUTLIER for a tile whose duplication is far
#' above its lane's median. Not a Picard tool (docs/06).
#' @param input character (Picard INPUT)
#' @param read_name_regex character (Picard READ_NAME_REGEX)
#' @param outlier_sd numeric (Picard OUTLIER_SD)
#' @param stop_after integer (Picard STOP_AFTER)
#' @param output character (Picard OUTPUT)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @param assume_sorted logical (Picard ASSUME_SORTED)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_duplicate_by_tile_metrics <- function(input, read_name_regex = NULL, outlier_sd = NULL, stop_after = NULL, output = NULL, validation_stringency = NULL, assume_sorted = NULL, reference_sequence = NULL) {
  .bm_tool("CollectDuplicateByTileMetrics", list(INPUT = input, READ_NAME_REGEX = read_name_regex, OUTLIER_SD = outlier_sd, STOP_AFTER = stop_after, OUTPUT = output, VALIDATION_STRINGENCY = validation_stringency, ASSUME_SORTED = assume_sorted, REFERENCE_SEQUENCE = reference_sequence))
}

#' CollectTelomereMetrics: one row of the 10 TelomereMetrics columns per accumulation
#' unit: reads holding at least TELOMERE_REPEAT_THRESHOLD copies of TTAGGG or CCCTAA,
#' reads of 48 to 52 percent GC, and TelSeq's telomere length estimate in kb; the
#' histogram counts reads by repeat count. Not a Picard tool (docs/telomere.md).
#' @param input character (Picard INPUT)
#' @param telomere_repeat_threshold integer (Picard TELOMERE_REPEAT_THRESHOLD)
#' @param repeat_ character (Picard REPEAT)
#' @param count_duplicates logical (Picard COUNT_DUPLICATES)
#' @param telomere_ends integer (Picard TELOMERE_ENDS)
#' @param genome_length_at_gc integer (Picard GENOME_LENGTH_AT_GC)
#' @param metric_accumulation_level character vector (Picard METRIC_ACCUMULATION_LEVEL)
#' @param stop_after integer (Picard STOP_AFTER)
#' @param output character (Picard OUTPUT)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @param assume_sorted logical (Picard ASSUME_SORTED)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_telomere_metrics <- function(input, telomere_repeat_threshold = NULL, repeat_ = NULL, count_duplicates = NULL, telomere_ends = NULL, genome_length_at_gc = NULL, metric_accumulation_level = NULL, stop_after = NULL, output = NULL, validation_stringency = NULL, assume_sorted = NULL, reference_sequence = NULL) {
  .bm_tool("CollectTelomereMetrics", list(INPUT = input, TELOMERE_REPEAT_THRESHOLD = telomere_repeat_threshold, REPEAT = repeat_, COUNT_DUPLICATES = count_duplicates, TELOMERE_ENDS = telomere_ends, GENOME_LENGTH_AT_GC = genome_length_at_gc, METRIC_ACCUMULATION_LEVEL = metric_accumulation_level, STOP_AFTER = stop_after, OUTPUT = output, VALIDATION_STRINGENCY = validation_stringency, ASSUME_SORTED = assume_sorted, REFERENCE_SEQUENCE = reference_sequence))
}

#' CollectIndexDepthMetrics: one row of the 12 IndexDepthMetrics columns per reference,
#' per contig group (AUTOSOME, X, Y, MT, ALT, DECOY, HLA, OTHER) and for ALL: the mapped
#' and placed unmapped counts of the .bai or .csi, MAPPED x READ_LENGTH / LENGTH as the
#' depth, the ratio to the autosomes, and on ALL the sex call, MT_COPY_NUMBER and
#' NO_COORDINATE. No whole read. Not a Picard tool (docs/06).
#' @param input character (Picard INPUT)
#' @param read_length integer (Picard READ_LENGTH)
#' @param read_length_sample integer (Picard READ_LENGTH_SAMPLE)
#' @param output character (Picard OUTPUT)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_index_depth_metrics <- function(input, read_length = NULL, read_length_sample = NULL, output = NULL) {
  .bm_tool("CollectIndexDepthMetrics", list(INPUT = input, READ_LENGTH = read_length, READ_LENGTH_SAMPLE = read_length_sample, OUTPUT = output))
}

#' AddCommentsToBam: no rows; OUTPUT gets the input BAM with one @CO line per COMMENT
#' after the header's own, every record copied unchanged.
#' @param input character (Picard INPUT)
#' @param comment character vector (Picard COMMENT)
#' @param output character (Picard OUTPUT)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param create_md5_file logical (Picard CREATE_MD5_FILE)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
add_comments_to_bam <- function(input, comment = NULL, output, compression_level = NULL, create_index = NULL, create_md5_file = NULL, reference_sequence = NULL, validation_stringency = NULL) {
  .bm_tool("AddCommentsToBam", list(INPUT = input, COMMENT = comment, OUTPUT = output, COMPRESSION_LEVEL = compression_level, CREATE_INDEX = create_index, CREATE_MD5_FILE = create_md5_file, REFERENCE_SEQUENCE = reference_sequence, VALIDATION_STRINGENCY = validation_stringency))
}

#' ReplaceSamHeader: no rows; OUTPUT gets the header of HEADER, then every record of the
#' input: a BAM; when the input name does not end in .bam, SAM text for a name ending in
#' .sam or a CRAM (with REFERENCE_SEQUENCE) for one ending in .cram.
#' @param input character (Picard INPUT)
#' @param header character (Picard HEADER)
#' @param output character (Picard OUTPUT)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param create_md5_file logical (Picard CREATE_MD5_FILE)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
replace_sam_header <- function(input, header, output, compression_level = NULL, create_index = NULL, create_md5_file = NULL, reference_sequence = NULL, validation_stringency = NULL) {
  .bm_tool("ReplaceSamHeader", list(INPUT = input, HEADER = header, OUTPUT = output, COMPRESSION_LEVEL = compression_level, CREATE_INDEX = create_index, CREATE_MD5_FILE = create_md5_file, REFERENCE_SEQUENCE = reference_sequence, VALIDATION_STRINGENCY = validation_stringency))
}

#' AddOATag: no rows; OUTPUT gets every record of the input with its alignment appended to
#' its OA tag (RNAME,POS,STRAND,CIGAR,MAPQ,NM;), or only the records over INTERVAL_LIST: a
#' BAM, SAM text for a name ending in .sam, or a CRAM (with REFERENCE_SEQUENCE) for one
#' ending in .cram.
#' @param input character (Picard INPUT)
#' @param interval_list character (Picard INTERVAL_LIST)
#' @param output character (Picard OUTPUT)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param create_md5_file logical (Picard CREATE_MD5_FILE)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
add_o_a_tag <- function(input, interval_list = NULL, output, compression_level = NULL, create_index = NULL, create_md5_file = NULL, reference_sequence = NULL, validation_stringency = NULL) {
  .bm_tool("AddOATag", list(INPUT = input, INTERVAL_LIST = interval_list, OUTPUT = output, COMPRESSION_LEVEL = compression_level, CREATE_INDEX = create_index, CREATE_MD5_FILE = create_md5_file, REFERENCE_SEQUENCE = reference_sequence, VALIDATION_STRINGENCY = validation_stringency))
}

#' CleanSam: no rows; OUTPUT gets every record of the input, a mapped record past the end
#' of its reference soft-clipped at its end, the MC of a mate past the end clipped the
#' same way, an unmapped record at MAPQ 0: a BAM, SAM text for a name ending in .sam, or a
#' CRAM (with REFERENCE_SEQUENCE) for one ending in .cram.
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param create_md5_file logical (Picard CREATE_MD5_FILE)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
clean_sam <- function(input, output, compression_level = NULL, create_index = NULL, create_md5_file = NULL, reference_sequence = NULL, validation_stringency = NULL) {
  .bm_tool("CleanSam", list(INPUT = input, OUTPUT = output, COMPRESSION_LEVEL = compression_level, CREATE_INDEX = create_index, CREATE_MD5_FILE = create_md5_file, REFERENCE_SEQUENCE = reference_sequence, VALIDATION_STRINGENCY = validation_stringency))
}

#' SetNmMdAndUqTags: no rows; OUTPUT gets every record of a coordinate-sorted input, each
#' mapped one with MD, NM and UQ computed against REFERENCE_SEQUENCE.
#' @param input character (Picard INPUT)
#' @param is_bisulfite_sequence logical (Picard IS_BISULFITE_SEQUENCE)
#' @param set_only_uq logical (Picard SET_ONLY_UQ)
#' @param output character (Picard OUTPUT)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param create_md5_file logical (Picard CREATE_MD5_FILE)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
set_nm_md_and_uq_tags <- function(input, is_bisulfite_sequence = NULL, set_only_uq = NULL, output, reference_sequence, compression_level = NULL, create_index = NULL, create_md5_file = NULL, validation_stringency = NULL) {
  .bm_tool("SetNmMdAndUqTags", list(INPUT = input, IS_BISULFITE_SEQUENCE = is_bisulfite_sequence, SET_ONLY_UQ = set_only_uq, OUTPUT = output, REFERENCE_SEQUENCE = reference_sequence, COMPRESSION_LEVEL = compression_level, CREATE_INDEX = create_index, CREATE_MD5_FILE = create_md5_file, VALIDATION_STRINGENCY = validation_stringency))
}

#' SetNmAndUqTags: deprecated name of SetNmMdAndUqTags, the same options and output: no
#' rows; OUTPUT gets every record, each mapped one with MD, NM and UQ.
#' @param input character (Picard INPUT)
#' @param is_bisulfite_sequence logical (Picard IS_BISULFITE_SEQUENCE)
#' @param set_only_uq logical (Picard SET_ONLY_UQ)
#' @param output character (Picard OUTPUT)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param create_md5_file logical (Picard CREATE_MD5_FILE)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
set_nm_and_uq_tags <- function(input, is_bisulfite_sequence = NULL, set_only_uq = NULL, output, reference_sequence, compression_level = NULL, create_index = NULL, create_md5_file = NULL, validation_stringency = NULL) {
  .bm_tool("SetNmAndUqTags", list(INPUT = input, IS_BISULFITE_SEQUENCE = is_bisulfite_sequence, SET_ONLY_UQ = set_only_uq, OUTPUT = output, REFERENCE_SEQUENCE = reference_sequence, COMPRESSION_LEVEL = compression_level, CREATE_INDEX = create_index, CREATE_MD5_FILE = create_md5_file, VALIDATION_STRINGENCY = validation_stringency))
}

#' AddOrReplaceReadGroups: no rows; OUTPUT gets every record of the input with its RG tag
#' set to RGID under the input header whose @RG lines are replaced by the one read group
#' the options give, sorted when SORT_ORDER differs from the input's: a BAM, SAM text for
#' a name ending in .sam, or a CRAM (with REFERENCE_SEQUENCE) for one ending in .cram.
#' @param input character (Picard INPUT)
#' @param rgid character (Picard RGID)
#' @param rglb character (Picard RGLB)
#' @param rgpl character (Picard RGPL)
#' @param rgpu character (Picard RGPU)
#' @param rgsm character (Picard RGSM)
#' @param rgcn character (Picard RGCN)
#' @param rgds character (Picard RGDS)
#' @param rgdt character (Picard RGDT)
#' @param rgpi integer (Picard RGPI)
#' @param rgpg character (Picard RGPG)
#' @param rgpm character (Picard RGPM)
#' @param rgks character (Picard RGKS)
#' @param rgfo character (Picard RGFO)
#' @param sort_order character (Picard SORT_ORDER)
#' @param output character (Picard OUTPUT)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param create_md5_file logical (Picard CREATE_MD5_FILE)
#' @param max_records_in_ram integer (Picard MAX_RECORDS_IN_RAM)
#' @param tmp_dir character vector (Picard TMP_DIR)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
add_or_replace_read_groups <- function(input, rgid = NULL, rglb, rgpl, rgpu, rgsm, rgcn = NULL, rgds = NULL, rgdt = NULL, rgpi = NULL, rgpg = NULL, rgpm = NULL, rgks = NULL, rgfo = NULL, sort_order = NULL, output, compression_level = NULL, create_index = NULL, create_md5_file = NULL, max_records_in_ram = NULL, tmp_dir = NULL, reference_sequence = NULL, validation_stringency = NULL) {
  .bm_tool("AddOrReplaceReadGroups", list(INPUT = input, RGID = rgid, RGLB = rglb, RGPL = rgpl, RGPU = rgpu, RGSM = rgsm, RGCN = rgcn, RGDS = rgds, RGDT = rgdt, RGPI = rgpi, RGPG = rgpg, RGPM = rgpm, RGKS = rgks, RGFO = rgfo, SORT_ORDER = sort_order, OUTPUT = output, COMPRESSION_LEVEL = compression_level, CREATE_INDEX = create_index, CREATE_MD5_FILE = create_md5_file, MAX_RECORDS_IN_RAM = max_records_in_ram, TMP_DIR = tmp_dir, REFERENCE_SEQUENCE = reference_sequence, VALIDATION_STRINGENCY = validation_stringency))
}

#' RevertOriginalBaseQualitiesAndAddMateCigar: no rows; OUTPUT gets every record with QUAL
#' restored from OQ, a CIGAR past the end of its reference soft-clipped, and MC, MQ and
#' the mate fields set from each mate, in SORT_ORDER: a BAM, SAM text for a name ending in
#' .sam, or a CRAM (with REFERENCE_SEQUENCE) for one ending in .cram. A file whose first
#' records need nothing is skipped and OUTPUT is not written.
#' @param input character (Picard INPUT)
#' @param sort_order character (Picard SORT_ORDER)
#' @param restore_original_qualities logical (Picard RESTORE_ORIGINAL_QUALITIES)
#' @param max_records_to_examine integer (Picard MAX_RECORDS_TO_EXAMINE)
#' @param output character (Picard OUTPUT)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param create_md5_file logical (Picard CREATE_MD5_FILE)
#' @param max_records_in_ram integer (Picard MAX_RECORDS_IN_RAM)
#' @param tmp_dir character vector (Picard TMP_DIR)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
revert_original_base_qualities_and_add_mate_cigar <- function(input, sort_order = NULL, restore_original_qualities = NULL, max_records_to_examine = NULL, output, compression_level = NULL, create_index = NULL, create_md5_file = NULL, max_records_in_ram = NULL, tmp_dir = NULL, reference_sequence = NULL, validation_stringency = NULL) {
  .bm_tool("RevertOriginalBaseQualitiesAndAddMateCigar", list(INPUT = input, SORT_ORDER = sort_order, RESTORE_ORIGINAL_QUALITIES = restore_original_qualities, MAX_RECORDS_TO_EXAMINE = max_records_to_examine, OUTPUT = output, COMPRESSION_LEVEL = compression_level, CREATE_INDEX = create_index, CREATE_MD5_FILE = create_md5_file, MAX_RECORDS_IN_RAM = max_records_in_ram, TMP_DIR = tmp_dir, REFERENCE_SEQUENCE = reference_sequence, VALIDATION_STRINGENCY = validation_stringency))
}

#' SplitSamByLibrary: no rows; OUTPUT (a directory) gets one BAM, or SAM text for SAM
#' input, per library of the header, and unknown.bam for the records without a library.
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param create_md5_file logical (Picard CREATE_MD5_FILE)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
split_sam_by_library <- function(input, output = NULL, compression_level = NULL, create_index = NULL, create_md5_file = NULL, reference_sequence = NULL, validation_stringency = NULL) {
  .bm_tool("SplitSamByLibrary", list(INPUT = input, OUTPUT = output, COMPRESSION_LEVEL = compression_level, CREATE_INDEX = create_index, CREATE_MD5_FILE = create_md5_file, REFERENCE_SEQUENCE = reference_sequence, VALIDATION_STRINGENCY = validation_stringency))
}

#' SplitSamByNumberOfReads: no rows; OUTPUT (a directory) gets the records in file order
#' over files of about the same size, OUT_PREFIX_0001.bam and on, a template never cut.
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param split_to_n_reads integer (Picard SPLIT_TO_N_READS)
#' @param split_to_n_files integer (Picard SPLIT_TO_N_FILES)
#' @param total_reads_in_input integer (Picard TOTAL_READS_IN_INPUT)
#' @param out_prefix character (Picard OUT_PREFIX)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param create_md5_file logical (Picard CREATE_MD5_FILE)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
split_sam_by_number_of_reads <- function(input, output, split_to_n_reads = NULL, split_to_n_files = NULL, total_reads_in_input = NULL, out_prefix = NULL, compression_level = NULL, create_index = NULL, create_md5_file = NULL, reference_sequence = NULL, validation_stringency = NULL) {
  .bm_tool("SplitSamByNumberOfReads", list(INPUT = input, OUTPUT = output, SPLIT_TO_N_READS = split_to_n_reads, SPLIT_TO_N_FILES = split_to_n_files, TOTAL_READS_IN_INPUT = total_reads_in_input, OUT_PREFIX = out_prefix, COMPRESSION_LEVEL = compression_level, CREATE_INDEX = create_index, CREATE_MD5_FILE = create_md5_file, REFERENCE_SEQUENCE = reference_sequence, VALIDATION_STRINGENCY = validation_stringency))
}

#' GatherBamFiles: no rows; OUTPUT gets the records of every INPUT in the order given
#' under the header of the first: BAM inputs block copied as Picard copies them, byte for
#' byte at COMPRESSION_LEVEL=0; with a SAM or CRAM input every record read and written
#' again.
#' @param input character vector (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param create_md5_file logical (Picard CREATE_MD5_FILE)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
gather_bam_files <- function(input, output, compression_level = NULL, create_index = NULL, create_md5_file = NULL, reference_sequence = NULL, validation_stringency = NULL) {
  .bm_tool("GatherBamFiles", list(INPUT = input, OUTPUT = output, COMPRESSION_LEVEL = compression_level, CREATE_INDEX = create_index, CREATE_MD5_FILE = create_md5_file, REFERENCE_SEQUENCE = reference_sequence, VALIDATION_STRINGENCY = validation_stringency))
}

#' CalculateReadGroupChecksum: writes the MD5 of the header's read groups as Picard
#' computes it (32 hex digits, no line end) to OUTPUT, or beside INPUT as
#' INPUT.read_group_md5. Returns one row: the checksum.
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
calculate_read_group_checksum <- function(input, output = NULL, validation_stringency = NULL) {
  .bm_tool("CalculateReadGroupChecksum", list(INPUT = input, OUTPUT = output, VALIDATION_STRINGENCY = validation_stringency))
}

#' CollectQualityYieldMetricsSNVQ: one row of read, base and Q20/Q30/Q40 totals, and the
#' same for the SNV qualities of the qa, qc, qg and qt tags (three per A, C, G or T base,
#' four per other base); INCLUDE_BQ_HISTOGRAM adds the quality histograms and the mean by
#' read index.
#' @param input character (Picard INPUT)
#' @param alternate_quality_attribute character (Picard ALTERNATE_QUALITY_ATTRIBUTE)
#' @param include_bq_histogram logical (Picard INCLUDE_BQ_HISTOGRAM)
#' @param include_secondary_alignments logical (Picard INCLUDE_SECONDARY_ALIGNMENTS)
#' @param include_supplemental_alignments logical (Picard INCLUDE_SUPPLEMENTAL_ALIGNMENTS)
#' @param stop_after integer (Picard STOP_AFTER)
#' @param output character (Picard OUTPUT)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @param assume_sorted logical (Picard ASSUME_SORTED)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_quality_yield_metrics_s_n_v_q <- function(input, alternate_quality_attribute = NULL, include_bq_histogram = NULL, include_secondary_alignments = NULL, include_supplemental_alignments = NULL, stop_after = NULL, output = NULL, validation_stringency = NULL, assume_sorted = NULL, reference_sequence = NULL) {
  .bm_tool("CollectQualityYieldMetricsSNVQ", list(INPUT = input, ALTERNATE_QUALITY_ATTRIBUTE = alternate_quality_attribute, INCLUDE_BQ_HISTOGRAM = include_bq_histogram, INCLUDE_SECONDARY_ALIGNMENTS = include_secondary_alignments, INCLUDE_SUPPLEMENTAL_ALIGNMENTS = include_supplemental_alignments, STOP_AFTER = stop_after, OUTPUT = output, VALIDATION_STRINGENCY = validation_stringency, ASSUME_SORTED = assume_sorted, REFERENCE_SEQUENCE = reference_sequence))
}

#' CollectUmiPrevalenceMetrics: a histogram of duplicate sets by the number of distinct
#' UMIs they hold (numUmis, duplicateSets), over mapped primary records with a UMI; no
#' metrics row.
#' @param input character (Picard INPUT)
#' @param minimum_mq integer (Picard MINIMUM_MQ)
#' @param barcode_tag character (Picard BARCODE_TAG)
#' @param barcode_bq character (Picard BARCODE_BQ)
#' @param minimum_barcode_bq integer (Picard MINIMUM_BARCODE_BQ)
#' @param filter_unpaired_reads logical (Picard FILTER_UNPAIRED_READS)
#' @param progress_step_interval integer (Picard PROGRESS_STEP_INTERVAL)
#' @param tmp_dir character vector (Picard TMP_DIR)
#' @param max_records_in_ram integer (Picard MAX_RECORDS_IN_RAM)
#' @param output character (Picard OUTPUT)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_umi_prevalence_metrics <- function(input, minimum_mq = NULL, barcode_tag = NULL, barcode_bq = NULL, minimum_barcode_bq = NULL, filter_unpaired_reads = NULL, progress_step_interval = NULL, tmp_dir = NULL, max_records_in_ram = NULL, output = NULL, validation_stringency = NULL, reference_sequence = NULL) {
  .bm_tool("CollectUmiPrevalenceMetrics", list(INPUT = input, MINIMUM_MQ = minimum_mq, BARCODE_TAG = barcode_tag, BARCODE_BQ = barcode_bq, MINIMUM_BARCODE_BQ = minimum_barcode_bq, FILTER_UNPAIRED_READS = filter_unpaired_reads, PROGRESS_STEP_INTERVAL = progress_step_interval, TMP_DIR = tmp_dir, MAX_RECORDS_IN_RAM = max_records_in_ram, OUTPUT = output, VALIDATION_STRINGENCY = validation_stringency, REFERENCE_SEQUENCE = reference_sequence))
}

#' CollectRrbsMetrics: METRICS_FILE_PREFIX is a prefix: PREFIX.rrbs_summary_metrics, one
#' row per accumulation unit, and PREFIX.rrbs_detail_metrics, one row per CpG site and
#' unit; Python returns one row per file: file and rows.
#' @param input character (Picard INPUT)
#' @param output character (Picard METRICS_FILE_PREFIX)
#' @param reference character (Picard REFERENCE)
#' @param c_quality_threshold integer (Picard C_QUALITY_THRESHOLD)
#' @param next_base_quality_threshold integer (Picard NEXT_BASE_QUALITY_THRESHOLD)
#' @param minimum_read_length integer (Picard MINIMUM_READ_LENGTH)
#' @param max_mismatch_rate numeric (Picard MAX_MISMATCH_RATE)
#' @param sequence_names character vector (Picard SEQUENCE_NAMES)
#' @param metric_accumulation_level character vector (Picard METRIC_ACCUMULATION_LEVEL)
#' @param assume_sorted logical (Picard ASSUME_SORTED)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_rrbs_metrics <- function(input, output, reference, c_quality_threshold = NULL, next_base_quality_threshold = NULL, minimum_read_length = NULL, max_mismatch_rate = NULL, sequence_names = NULL, metric_accumulation_level = NULL, assume_sorted = NULL, validation_stringency = NULL) {
  .bm_tool("CollectRrbsMetrics", list(INPUT = input, METRICS_FILE_PREFIX = output, REFERENCE = reference, C_QUALITY_THRESHOLD = c_quality_threshold, NEXT_BASE_QUALITY_THRESHOLD = next_base_quality_threshold, MINIMUM_READ_LENGTH = minimum_read_length, MAX_MISMATCH_RATE = max_mismatch_rate, SEQUENCE_NAMES = sequence_names, METRIC_ACCUMULATION_LEVEL = metric_accumulation_level, ASSUME_SORTED = assume_sorted, VALIDATION_STRINGENCY = validation_stringency))
}

#' CreateBafRegressMetricsFile: one BafRegressMetrics row per sample line of the
#' bafRegress output INPUT; the file is OUTPUT.bafregress_metrics. Python returns one row
#' per file: file and rows.
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
create_baf_regress_metrics_file <- function(input, output) {
  .bm_tool("CreateBafRegressMetricsFile", list(INPUT = input, OUTPUT = output))
}

#' CreateVerifyIDIntensityContaminationMetricsFile: one
#' VerifyIDIntensityContaminationMetrics row per result line of the VerifyIDIntensity
#' output INPUT; the file is OUTPUT.verifyidintensity_metrics. Python returns one row per
#' file: file and rows.
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
create_verify_i_d_intensity_contamination_metrics_file <- function(input, output) {
  .bm_tool("CreateVerifyIDIntensityContaminationMetricsFile", list(INPUT = input, OUTPUT = output))
}

#' CollectArraysVariantCallingMetrics: the input is an arrays VCF as GtcToVcf writes it,
#' with its index. OUTPUT is a prefix: PREFIX.arrays_variant_calling_detail_metrics (one
#' row per sample), PREFIX.arrays_variant_calling_summary_metrics and
#' PREFIX.arrays_control_code_summary_metrics; Python returns one row per file: file and
#' rows.
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param dbsnp character (Picard DBSNP)
#' @param call_rate_pf_threshold numeric (Picard CALL_RATE_PF_THRESHOLD)
#' @param num_processors integer (Picard NUM_PROCESSORS)
#' @param sequence_dictionary character (Picard SEQUENCE_DICTIONARY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_arrays_variant_calling_metrics <- function(input, output, dbsnp, call_rate_pf_threshold = NULL, num_processors = NULL, sequence_dictionary = NULL) {
  .bm_tool("CollectArraysVariantCallingMetrics", list(INPUT = input, OUTPUT = output, DBSNP = dbsnp, CALL_RATE_PF_THRESHOLD = call_rate_pf_threshold, NUM_PROCESSORS = num_processors, SEQUENCE_DICTIONARY = sequence_dictionary))
}

#' IntervalListTools: one row per interval written (list, contig, start, end, strand,
#' name; list counts the scatter lists from 1); OUTPUT gets the interval list, or the
#' scatter directory when SCATTER_COUNT is above 1.
#' @param input character vector (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param padding integer (Picard PADDING)
#' @param unique logical (Picard UNIQUE)
#' @param dont_merge_abutting logical (Picard DONT_MERGE_ABUTTING)
#' @param sort logical (Picard SORT)
#' @param action character (Picard ACTION)
#' @param second_input character vector (Picard SECOND_INPUT)
#' @param comment character vector (Picard COMMENT)
#' @param scatter_count integer (Picard SCATTER_COUNT)
#' @param scatter_content integer (Picard SCATTER_CONTENT)
#' @param include_filtered logical (Picard INCLUDE_FILTERED)
#' @param break_bands_at_multiples_of integer (Picard BREAK_BANDS_AT_MULTIPLES_OF)
#' @param subdivision_mode character (Picard SUBDIVISION_MODE)
#' @param invert logical (Picard INVERT)
#' @param output_value character (Picard OUTPUT_VALUE)
#' @param count_output character (Picard COUNT_OUTPUT)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
interval_list_tools <- function(input, output = NULL, padding = NULL, unique = NULL, dont_merge_abutting = NULL, sort = NULL, action = NULL, second_input = NULL, comment = NULL, scatter_count = NULL, scatter_content = NULL, include_filtered = NULL, break_bands_at_multiples_of = NULL, subdivision_mode = NULL, invert = NULL, output_value = NULL, count_output = NULL) {
  .bm_tool("IntervalListTools", list(INPUT = input, OUTPUT = output, PADDING = padding, UNIQUE = unique, DONT_MERGE_ABUTTING = dont_merge_abutting, SORT = sort, ACTION = action, SECOND_INPUT = second_input, COMMENT = comment, SCATTER_COUNT = scatter_count, SCATTER_CONTENT = scatter_content, INCLUDE_FILTERED = include_filtered, BREAK_BANDS_AT_MULTIPLES_OF = break_bands_at_multiples_of, SUBDIVISION_MODE = subdivision_mode, INVERT = invert, OUTPUT_VALUE = output_value, COUNT_OUTPUT = count_output))
}

#' IntervalListToBed: writes OUTPUT as a BED: one line per interval of the interval list
#' (contig, 0-based start, end, name, SCORE, strand). Returns one row per line.
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param score integer (Picard SCORE)
#' @param sort logical (Picard SORT)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
interval_list_to_bed <- function(input, output, score = NULL, sort = NULL) {
  .bm_tool("IntervalListToBed", list(INPUT = input, OUTPUT = output, SCORE = score, SORT = sort))
}

#' VcfToIntervalList: writes OUTPUT as an interval list: the VCF's ##contig lines as @SQ
#' lines, then one interval per record (POS to END), neighbours that overlap or abut
#' merged. Returns one row per interval.
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param include_filtered logical (Picard INCLUDE_FILTERED)
#' @param variant_id_method character (Picard VARIANT_ID_METHOD)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
vcf_to_interval_list <- function(input, output, include_filtered = NULL, variant_id_method = NULL) {
  .bm_tool("VcfToIntervalList", list(INPUT = input, OUTPUT = output, INCLUDE_FILTERED = include_filtered, VARIANT_ID_METHOD = variant_id_method))
}

#' ScatterIntervalsByNs: writes the reference as an interval list of ACGTmer and Nmer runs
#' (N, n and . are N; an N run of at most MAX_TO_MERGE bases stays inside the ACGTmer
#' around it) to OUTPUT. Returns one row per contig: length, then the ACGTmer and Nmer
#' intervals and bases.
#' @param reference character (Picard REFERENCE)
#' @param output character (Picard OUTPUT)
#' @param output_type character (Picard OUTPUT_TYPE)
#' @param max_to_merge integer (Picard MAX_TO_MERGE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
scatter_intervals_by_ns <- function(reference, output = NULL, output_type = NULL, max_to_merge = NULL) {
  .bm_tool("ScatterIntervalsByNs", list(REFERENCE = reference, OUTPUT = output, OUTPUT_TYPE = output_type, MAX_TO_MERGE = max_to_merge))
}

#' NonNFastaSize: counts the bases of a FASTA that are not N or n (IUPAC codes and .
#' count), inside INTERVALS when given, and writes the number and a line end. Returns one
#' row: the count.
#' @param input character (Picard INPUT)
#' @param intervals character (Picard INTERVALS)
#' @param output character (Picard OUTPUT)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
non_n_fasta_size <- function(input, intervals = NULL, output = NULL) {
  .bm_tool("NonNFastaSize", list(INPUT = input, INTERVALS = intervals, OUTPUT = output))
}

#' NormalizeFasta: rewrites a FASTA with every sequence in lines of LINE_LENGTH bases
#' (default 100), the last line shorter, case kept; TRUNCATE_SEQUENCE_NAMES_AT_WHITESPACE
#' cuts each name at its first whitespace. A .dict beside INPUT sets each sequence's
#' length as Picard reads it. Returns one row per sequence: its name and bases.
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param line_length integer (Picard LINE_LENGTH)
#' @param truncate_sequence_names_at_whitespace logical (Picard TRUNCATE_SEQUENCE_NAMES_AT_WHITESPACE)
#' @param verbosity character (Picard VERBOSITY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
normalize_fasta <- function(input, output = NULL, line_length = NULL, truncate_sequence_names_at_whitespace = NULL, verbosity = NULL) {
  .bm_tool("NormalizeFasta", list(INPUT = input, OUTPUT = output, LINE_LENGTH = line_length, TRUNCATE_SEQUENCE_NAMES_AT_WHITESPACE = truncate_sequence_names_at_whitespace, VERBOSITY = verbosity))
}

#' MergeSamFiles: no rows; OUTPUT gets the records of every INPUT under one merged header,
#' merged in SORT_ORDER when the inputs are in it, else sorted: a BAM, SAM text for a name
#' ending in .sam, or a CRAM (with REFERENCE_SEQUENCE) for one ending in .cram.
#' @param input character vector (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param sort_order character (Picard SORT_ORDER)
#' @param assume_sorted logical (Picard ASSUME_SORTED)
#' @param merge_sequence_dictionaries logical (Picard MERGE_SEQUENCE_DICTIONARIES)
#' @param comment character vector (Picard COMMENT)
#' @param intervals character (Picard INTERVALS)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param create_md5_file logical (Picard CREATE_MD5_FILE)
#' @param max_records_in_ram integer (Picard MAX_RECORDS_IN_RAM)
#' @param tmp_dir character vector (Picard TMP_DIR)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
merge_sam_files <- function(input, output, sort_order = NULL, assume_sorted = NULL, merge_sequence_dictionaries = NULL, comment = NULL, intervals = NULL, compression_level = NULL, create_index = NULL, create_md5_file = NULL, max_records_in_ram = NULL, tmp_dir = NULL, reference_sequence = NULL, validation_stringency = NULL) {
  .bm_tool("MergeSamFiles", list(INPUT = input, OUTPUT = output, SORT_ORDER = sort_order, ASSUME_SORTED = assume_sorted, MERGE_SEQUENCE_DICTIONARIES = merge_sequence_dictionaries, COMMENT = comment, INTERVALS = intervals, COMPRESSION_LEVEL = compression_level, CREATE_INDEX = create_index, CREATE_MD5_FILE = create_md5_file, MAX_RECORDS_IN_RAM = max_records_in_ram, TMP_DIR = tmp_dir, REFERENCE_SEQUENCE = reference_sequence, VALIDATION_STRINGENCY = validation_stringency))
}

#' ReorderSam: no rows; OUTPUT gets every record of the input under the sequence
#' dictionary of SEQUENCE_DICTIONARY, references matched by name, a record on a contig the
#' dictionary lacks made unplaced, sorted again in the input's order: a BAM, SAM text for
#' a name ending in .sam, or a CRAM (with REFERENCE_SEQUENCE) for one ending in .cram.
#' @param input character (Picard INPUT)
#' @param sequence_dictionary character (Picard SEQUENCE_DICTIONARY)
#' @param allow_incomplete_dict_concordance logical (Picard ALLOW_INCOMPLETE_DICT_CONCORDANCE)
#' @param allow_contig_length_discordance logical (Picard ALLOW_CONTIG_LENGTH_DISCORDANCE)
#' @param output character (Picard OUTPUT)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param create_md5_file logical (Picard CREATE_MD5_FILE)
#' @param max_records_in_ram integer (Picard MAX_RECORDS_IN_RAM)
#' @param tmp_dir character vector (Picard TMP_DIR)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
reorder_sam <- function(input, sequence_dictionary, allow_incomplete_dict_concordance = NULL, allow_contig_length_discordance = NULL, output, compression_level = NULL, create_index = NULL, create_md5_file = NULL, max_records_in_ram = NULL, tmp_dir = NULL, reference_sequence = NULL, validation_stringency = NULL) {
  .bm_tool("ReorderSam", list(INPUT = input, SEQUENCE_DICTIONARY = sequence_dictionary, ALLOW_INCOMPLETE_DICT_CONCORDANCE = allow_incomplete_dict_concordance, ALLOW_CONTIG_LENGTH_DISCORDANCE = allow_contig_length_discordance, OUTPUT = output, COMPRESSION_LEVEL = compression_level, CREATE_INDEX = create_index, CREATE_MD5_FILE = create_md5_file, MAX_RECORDS_IN_RAM = max_records_in_ram, TMP_DIR = tmp_dir, REFERENCE_SEQUENCE = reference_sequence, VALIDATION_STRINGENCY = validation_stringency))
}

#' FixMateInformation: no rows; OUTPUT gets every record of every INPUT with the mate
#' fields, MQ, MC and TLEN of each pair set from its mate, in SORT_ORDER: a BAM, SAM text
#' for a name ending in .sam, or a CRAM (with REFERENCE_SEQUENCE) for one ending in .cram.
#' Without OUTPUT the one INPUT is rewritten in place.
#' @param input character vector (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param sort_order character (Picard SORT_ORDER)
#' @param assume_sorted logical (Picard ASSUME_SORTED)
#' @param add_mate_cigar logical (Picard ADD_MATE_CIGAR)
#' @param ignore_missing_mates logical (Picard IGNORE_MISSING_MATES)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param create_md5_file logical (Picard CREATE_MD5_FILE)
#' @param max_records_in_ram integer (Picard MAX_RECORDS_IN_RAM)
#' @param tmp_dir character vector (Picard TMP_DIR)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
fix_mate_information <- function(input, output = NULL, sort_order = NULL, assume_sorted = NULL, add_mate_cigar = NULL, ignore_missing_mates = NULL, compression_level = NULL, create_index = NULL, create_md5_file = NULL, max_records_in_ram = NULL, tmp_dir = NULL, reference_sequence = NULL, validation_stringency = NULL) {
  .bm_tool("FixMateInformation", list(INPUT = input, OUTPUT = output, SORT_ORDER = sort_order, ASSUME_SORTED = assume_sorted, ADD_MATE_CIGAR = add_mate_cigar, IGNORE_MISSING_MATES = ignore_missing_mates, COMPRESSION_LEVEL = compression_level, CREATE_INDEX = create_index, CREATE_MD5_FILE = create_md5_file, MAX_RECORDS_IN_RAM = max_records_in_ram, TMP_DIR = tmp_dir, REFERENCE_SEQUENCE = reference_sequence, VALIDATION_STRINGENCY = validation_stringency))
}

#' FilterSamReads: no rows; OUTPUT gets the records of INPUT that FILTER keeps (aligned or
#' unmapped reads, a read name list, tag values, pairs over intervals), in SORT_ORDER: a
#' BAM, SAM text for a name ending in .sam, or a CRAM (with REFERENCE_SEQUENCE) for one
#' ending in .cram.
#' @param input character (Picard INPUT)
#' @param filter character (Picard FILTER)
#' @param read_list_file character (Picard READ_LIST_FILE)
#' @param interval_list character (Picard INTERVAL_LIST)
#' @param tag character (Picard TAG)
#' @param tag_value character vector (Picard TAG_VALUE)
#' @param sort_order character (Picard SORT_ORDER)
#' @param write_reads_files logical (Picard WRITE_READS_FILES)
#' @param output character (Picard OUTPUT)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param create_md5_file logical (Picard CREATE_MD5_FILE)
#' @param max_records_in_ram integer (Picard MAX_RECORDS_IN_RAM)
#' @param tmp_dir character vector (Picard TMP_DIR)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
filter_sam_reads <- function(input, filter, read_list_file = NULL, interval_list = NULL, tag = NULL, tag_value = NULL, sort_order = NULL, write_reads_files = NULL, output, compression_level = NULL, create_index = NULL, create_md5_file = NULL, max_records_in_ram = NULL, tmp_dir = NULL, reference_sequence = NULL, validation_stringency = NULL) {
  .bm_tool("FilterSamReads", list(INPUT = input, FILTER = filter, READ_LIST_FILE = read_list_file, INTERVAL_LIST = interval_list, TAG = tag, TAG_VALUE = tag_value, SORT_ORDER = sort_order, WRITE_READS_FILES = write_reads_files, OUTPUT = output, COMPRESSION_LEVEL = compression_level, CREATE_INDEX = create_index, CREATE_MD5_FILE = create_md5_file, MAX_RECORDS_IN_RAM = max_records_in_ram, TMP_DIR = tmp_dir, REFERENCE_SEQUENCE = reference_sequence, VALIDATION_STRINGENCY = validation_stringency))
}

#' DownsampleSam: no rows, or the QualityYieldMetrics row of the records kept with
#' METRICS_FILE; OUTPUT gets the records of a random part of the templates (a template's
#' records kept or dropped together) with a @PG line: a BAM, SAM text for a name ending in
#' .sam, or a CRAM (with REFERENCE_SEQUENCE) for one ending in .cram.
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param metrics_file character (Picard METRICS_FILE)
#' @param strategy character (Picard STRATEGY)
#' @param random_seed character (Picard RANDOM_SEED)
#' @param probability numeric (Picard PROBABILITY)
#' @param accuracy numeric (Picard ACCURACY)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param create_md5_file logical (Picard CREATE_MD5_FILE)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
downsample_sam <- function(input, output, metrics_file = NULL, strategy = NULL, random_seed = NULL, probability = NULL, accuracy = NULL, compression_level = NULL, create_index = NULL, create_md5_file = NULL, reference_sequence = NULL, validation_stringency = NULL) {
  .bm_tool("DownsampleSam", list(INPUT = input, OUTPUT = output, METRICS_FILE = metrics_file, STRATEGY = strategy, RANDOM_SEED = random_seed, PROBABILITY = probability, ACCURACY = accuracy, COMPRESSION_LEVEL = compression_level, CREATE_INDEX = create_index, CREATE_MD5_FILE = create_md5_file, REFERENCE_SEQUENCE = reference_sequence, VALIDATION_STRINGENCY = validation_stringency))
}

#' PositionBasedDownsampleSam: no rows; OUTPUT gets the records whose read name places
#' them in a circle of area FRACTION on each tile of the flow cell (outside one of area 1
#' - FRACTION above 0.5), duplicate flags cleared, with a @PG line: a BAM, SAM text for a
#' name ending in .sam, or a CRAM (with REFERENCE_SEQUENCE) for one ending in .cram.
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param fraction numeric (Picard FRACTION)
#' @param remove_duplicate_information logical (Picard REMOVE_DUPLICATE_INFORMATION)
#' @param read_name_regex character (Picard READ_NAME_REGEX)
#' @param stop_after character (Picard STOP_AFTER)
#' @param allow_multiple_downsampling_despite_warnings logical (Picard ALLOW_MULTIPLE_DOWNSAMPLING_DESPITE_WARNINGS)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param create_md5_file logical (Picard CREATE_MD5_FILE)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
position_based_downsample_sam <- function(input, output, fraction, remove_duplicate_information = NULL, read_name_regex = NULL, stop_after = NULL, allow_multiple_downsampling_despite_warnings = NULL, compression_level = NULL, create_index = NULL, create_md5_file = NULL, reference_sequence = NULL, validation_stringency = NULL) {
  .bm_tool("PositionBasedDownsampleSam", list(INPUT = input, OUTPUT = output, FRACTION = fraction, REMOVE_DUPLICATE_INFORMATION = remove_duplicate_information, READ_NAME_REGEX = read_name_regex, STOP_AFTER = stop_after, ALLOW_MULTIPLE_DOWNSAMPLING_DESPITE_WARNINGS = allow_multiple_downsampling_despite_warnings, COMPRESSION_LEVEL = compression_level, CREATE_INDEX = create_index, CREATE_MD5_FILE = create_md5_file, REFERENCE_SEQUENCE = reference_sequence, VALIDATION_STRINGENCY = validation_stringency))
}

#' SamFormatConverter: no rows; OUTPUT gets every record of INPUT unchanged, as SAM text
#' for a name ending in .sam, a CRAM for one ending in .cram, else a BAM.
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param create_md5_file logical (Picard CREATE_MD5_FILE)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
sam_format_converter <- function(input, output, compression_level = NULL, create_index = NULL, create_md5_file = NULL, reference_sequence = NULL, validation_stringency = NULL) {
  .bm_tool("SamFormatConverter", list(INPUT = input, OUTPUT = output, COMPRESSION_LEVEL = compression_level, CREATE_INDEX = create_index, CREATE_MD5_FILE = create_md5_file, REFERENCE_SEQUENCE = reference_sequence, VALIDATION_STRINGENCY = validation_stringency))
}

#' CompareSAMs: one SamComparisonMetric row for two SAM, BAM or CRAM files: the pairs of
#' primary records that map to the same place, differ, are unmapped or missing on a side,
#' the duplicate flags that differ, and ARE_EQUAL. The command line prints each header
#' difference and exits 1 when the files differ.
#' @param input character vector (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param lenient_header logical (Picard LENIENT_HEADER)
#' @param lenient_dup logical (Picard LENIENT_DUP)
#' @param lenient_low_mq_alignment logical (Picard LENIENT_LOW_MQ_ALIGNMENT)
#' @param lenient_unknown_mq_alignment logical (Picard LENIENT_UNKNOWN_MQ_ALIGNMENT)
#' @param low_mq_threshold integer (Picard LOW_MQ_THRESHOLD)
#' @param compare_mq logical (Picard COMPARE_MQ)
#' @param tmp_dir character vector (Picard TMP_DIR)
#' @param max_records_in_ram integer (Picard MAX_RECORDS_IN_RAM)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
compare_s_a_ms <- function(input, output = NULL, lenient_header = NULL, lenient_dup = NULL, lenient_low_mq_alignment = NULL, lenient_unknown_mq_alignment = NULL, low_mq_threshold = NULL, compare_mq = NULL, tmp_dir = NULL, max_records_in_ram = NULL, reference_sequence = NULL, validation_stringency = NULL) {
  .bm_tool("CompareSAMs", list(INPUT = input, OUTPUT = output, LENIENT_HEADER = lenient_header, LENIENT_DUP = lenient_dup, LENIENT_LOW_MQ_ALIGNMENT = lenient_low_mq_alignment, LENIENT_UNKNOWN_MQ_ALIGNMENT = lenient_unknown_mq_alignment, LOW_MQ_THRESHOLD = low_mq_threshold, COMPARE_MQ = compare_mq, TMP_DIR = tmp_dir, MAX_RECORDS_IN_RAM = max_records_in_ram, REFERENCE_SEQUENCE = reference_sequence, VALIDATION_STRINGENCY = validation_stringency))
}

#' CheckTerminatorBlock: one row (file, termination) saying how a BGZF file ends:
#' HAS_TERMINATOR_BLOCK, HAS_HEALTHY_LAST_BLOCK or DEFECTIVE, from its last 64 KiB; the
#' command prints the name and exits 100 on DEFECTIVE.
#' @param input character (Picard INPUT)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
check_terminator_block <- function(input) {
  .bm_tool("CheckTerminatorBlock", list(INPUT = input))
}

#' SplitVcfs: writes the SNP records of a VCF to SNP_OUTPUT and its indel records to
#' INDEL_OUTPUT, both under the input header; STRICT fails on any other type. Returns one
#' row: the records written to each file and those dropped.
#' @param input character (Picard INPUT)
#' @param snp_output character (Picard SNP_OUTPUT)
#' @param indel_output character (Picard INDEL_OUTPUT)
#' @param sequence_dictionary character (Picard SEQUENCE_DICTIONARY)
#' @param strict logical (Picard STRICT)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param verbosity character (Picard VERBOSITY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
split_vcfs <- function(input, snp_output, indel_output, sequence_dictionary = NULL, strict = NULL, create_index = NULL, compression_level = NULL, verbosity = NULL) {
  .bm_tool("SplitVcfs", list(INPUT = input, SNP_OUTPUT = snp_output, INDEL_OUTPUT = indel_output, SEQUENCE_DICTIONARY = sequence_dictionary, STRICT = strict, CREATE_INDEX = create_index, COMPRESSION_LEVEL = compression_level, VERBOSITY = verbosity))
}

#' MakeSitesOnlyVcf: writes OUTPUT: every record of the VCF without its genotypes, or with
#' those of the SAMPLE names only, the site columns and INFO as read. Returns one row: the
#' records written.
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param sample character vector (Picard SAMPLE)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
make_sites_only_vcf <- function(input, output, sample = NULL, create_index = NULL, compression_level = NULL, validation_stringency = NULL) {
  .bm_tool("MakeSitesOnlyVcf", list(INPUT = input, OUTPUT = output, SAMPLE = sample, CREATE_INDEX = create_index, COMPRESSION_LEVEL = compression_level, VALIDATION_STRINGENCY = validation_stringency))
}

#' MakeVcfSampleNameMap: writes OUTPUT, a TSV of one line per input VCF: the input as
#' given, a tab, and the one sample its header names. Returns one row per line.
#' @param input character vector (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
make_vcf_sample_name_map <- function(input, output) {
  .bm_tool("MakeVcfSampleNameMap", list(INPUT = input, OUTPUT = output))
}

#' RenameSampleInVcf: writes OUTPUT: the VCF with its one sample renamed to
#' NEW_SAMPLE_NAME, records as read. Returns one row: the records written.
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param old_sample_name character (Picard OLD_SAMPLE_NAME)
#' @param new_sample_name character (Picard NEW_SAMPLE_NAME)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
rename_sample_in_vcf <- function(input, output, old_sample_name = NULL, new_sample_name, create_index = NULL, compression_level = NULL, validation_stringency = NULL) {
  .bm_tool("RenameSampleInVcf", list(INPUT = input, OUTPUT = output, OLD_SAMPLE_NAME = old_sample_name, NEW_SAMPLE_NAME = new_sample_name, CREATE_INDEX = create_index, COMPRESSION_LEVEL = compression_level, VALIDATION_STRINGENCY = validation_stringency))
}

#' UpdateVcfSequenceDictionary: writes OUTPUT: every record of the VCF under a header
#' whose ##contig lines are those of SEQUENCE_DICTIONARY (ID, length and assembly only).
#' Returns one row: the records written.
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param sequence_dictionary character (Picard SEQUENCE_DICTIONARY)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
update_vcf_sequence_dictionary <- function(input, output, sequence_dictionary, create_index = NULL, compression_level = NULL, validation_stringency = NULL) {
  .bm_tool("UpdateVcfSequenceDictionary", list(INPUT = input, OUTPUT = output, SEQUENCE_DICTIONARY = sequence_dictionary, CREATE_INDEX = create_index, COMPRESSION_LEVEL = compression_level, VALIDATION_STRINGENCY = validation_stringency))
}

#' FilterVcf: writes OUTPUT: every record of the VCF with its FILTER set from the allele
#' balance, strand bias and QD filters and its genotypes filtered by GQ and DP (FT).
#' Returns one row: the records written.
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param min_ab numeric (Picard MIN_AB)
#' @param min_dp integer (Picard MIN_DP)
#' @param min_gq integer (Picard MIN_GQ)
#' @param max_fs numeric (Picard MAX_FS)
#' @param min_qd numeric (Picard MIN_QD)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
filter_vcf <- function(input, output, min_ab = NULL, min_dp = NULL, min_gq = NULL, max_fs = NULL, min_qd = NULL, create_index = NULL, compression_level = NULL, validation_stringency = NULL) {
  .bm_tool("FilterVcf", list(INPUT = input, OUTPUT = output, MIN_AB = min_ab, MIN_DP = min_dp, MIN_GQ = min_gq, MAX_FS = max_fs, MIN_QD = min_qd, CREATE_INDEX = create_index, COMPRESSION_LEVEL = compression_level, VALIDATION_STRINGENCY = validation_stringency))
}

#' FixVcfHeader: writes OUTPUT: every record of the VCF under the header of HEADER, or
#' under its own header with a line added for each FILTER, INFO and FORMAT key it lacks,
#' and an index beside it. Returns one row: the records written.
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param header character (Picard HEADER)
#' @param enforce_same_samples logical (Picard ENFORCE_SAME_SAMPLES)
#' @param check_first_n_records integer (Picard CHECK_FIRST_N_RECORDS)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
fix_vcf_header <- function(input, output, header = NULL, enforce_same_samples = NULL, check_first_n_records = NULL, compression_level = NULL) {
  .bm_tool("FixVcfHeader", list(INPUT = input, OUTPUT = output, HEADER = header, ENFORCE_SAME_SAMPLES = enforce_same_samples, CHECK_FIRST_N_RECORDS = check_first_n_records, COMPRESSION_LEVEL = compression_level))
}

#' GatherVcfs: no rows; OUTPUT gets the records of every INPUT VCF in the order given
#' under the header of the first, after checking their dictionaries, samples and first
#' records; BGZF inputs into a .vcf.gz OUTPUT are block copied as Picard copies them.
#' @param input character vector (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param comment character vector (Picard COMMENT)
#' @param reorder_input_by_first_variant logical (Picard REORDER_INPUT_BY_FIRST_VARIANT)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
gather_vcfs <- function(input, output, comment = NULL, reorder_input_by_first_variant = NULL, create_index = NULL, compression_level = NULL) {
  .bm_tool("GatherVcfs", list(INPUT = input, OUTPUT = output, COMMENT = comment, REORDER_INPUT_BY_FIRST_VARIANT = reorder_input_by_first_variant, CREATE_INDEX = create_index, COMPRESSION_LEVEL = compression_level))
}

#' SortVcf: no rows; OUTPUT gets the records of every INPUT VCF sorted by contig and
#' position under the merged header, the samples in sorted order; the inputs must share
#' their dictionary (or take SEQUENCE_DICTIONARY) and their samples.
#' @param input character vector (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param sequence_dictionary character (Picard SEQUENCE_DICTIONARY)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param max_records_in_ram integer (Picard MAX_RECORDS_IN_RAM)
#' @param tmp_dir character vector (Picard TMP_DIR)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
sort_vcf <- function(input, output, sequence_dictionary = NULL, create_index = NULL, compression_level = NULL, max_records_in_ram = NULL, tmp_dir = NULL, validation_stringency = NULL) {
  .bm_tool("SortVcf", list(INPUT = input, OUTPUT = output, SEQUENCE_DICTIONARY = sequence_dictionary, CREATE_INDEX = create_index, COMPRESSION_LEVEL = compression_level, MAX_RECORDS_IN_RAM = max_records_in_ram, TMP_DIR = tmp_dir, VALIDATION_STRINGENCY = validation_stringency))
}

#' MergeVcfs: no rows; OUTPUT gets the records of every INPUT VCF merged by contig and
#' start under the merged header, the sample columns sorted by name; an input with no
#' ##contig lines takes SEQUENCE_DICTIONARY or the first input's.
#' @param input character vector (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param sequence_dictionary character (Picard SEQUENCE_DICTIONARY)
#' @param comment character vector (Picard COMMENT)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
merge_vcfs <- function(input, output, sequence_dictionary = NULL, comment = NULL, create_index = NULL, compression_level = NULL, validation_stringency = NULL) {
  .bm_tool("MergeVcfs", list(INPUT = input, OUTPUT = output, SEQUENCE_DICTIONARY = sequence_dictionary, COMMENT = comment, CREATE_INDEX = create_index, COMPRESSION_LEVEL = compression_level, VALIDATION_STRINGENCY = validation_stringency))
}

#' FindMendelianViolations: one row per trio of the PED whose three samples are in the
#' VCF: the variant sites where the trio could be judged and the Mendelian violations by
#' type; VCF_DIR gets one VCF of violations per family.
#' @param input character (Picard INPUT)
#' @param trios character (Picard TRIOS)
#' @param output character (Picard OUTPUT)
#' @param min_gq integer (Picard MIN_GQ)
#' @param min_dp integer (Picard MIN_DP)
#' @param min_het_fraction numeric (Picard MIN_HET_FRACTION)
#' @param vcf_dir character (Picard VCF_DIR)
#' @param skip_chroms character vector (Picard SKIP_CHROMS)
#' @param male_chroms character vector (Picard MALE_CHROMS)
#' @param female_chroms character vector (Picard FEMALE_CHROMS)
#' @param pseudo_autosomal_regions character vector (Picard PSEUDO_AUTOSOMAL_REGIONS)
#' @param thread_count integer (Picard THREAD_COUNT)
#' @param tab_mode logical (Picard TAB_MODE)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
find_mendelian_violations <- function(input, trios, output, min_gq = NULL, min_dp = NULL, min_het_fraction = NULL, vcf_dir = NULL, skip_chroms = NULL, male_chroms = NULL, female_chroms = NULL, pseudo_autosomal_regions = NULL, thread_count = NULL, tab_mode = NULL, validation_stringency = NULL) {
  .bm_tool("FindMendelianViolations", list(INPUT = input, TRIOS = trios, OUTPUT = output, MIN_GQ = min_gq, MIN_DP = min_dp, MIN_HET_FRACTION = min_het_fraction, VCF_DIR = vcf_dir, SKIP_CHROMS = skip_chroms, MALE_CHROMS = male_chroms, FEMALE_CHROMS = female_chroms, PSEUDO_AUTOSOMAL_REGIONS = pseudo_autosomal_regions, THREAD_COUNT = thread_count, TAB_MODE = tab_mode, VALIDATION_STRINGENCY = validation_stringency))
}

#' CombineGenotypingArrayVcfs: no rows; OUTPUT gets the records of every INPUT arrays VCF
#' combined site by site: one sample list, the headers merged less the sample-specific
#' lines, genotypes pooled and AC, AF and AN counted anew.
#' @param input character vector (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
combine_genotyping_array_vcfs <- function(input, output, create_index = NULL, compression_level = NULL, validation_stringency = NULL) {
  .bm_tool("CombineGenotypingArrayVcfs", list(INPUT = input, OUTPUT = output, CREATE_INDEX = create_index, COMPRESSION_LEVEL = compression_level, VALIDATION_STRINGENCY = validation_stringency))
}

#' MergePedIntoVcf: writes OUTPUT: the single-sample VCF with each genotype replaced by
#' the zCall alleles of PED_FILE (GT, GTZ), the original one kept as GTA, and zthresh_X
#' and zthresh_Y from the thresholds file. Returns one row: the records written.
#' @param original_vcf character (Picard ORIGINAL_VCF)
#' @param ped_file character (Picard PED_FILE)
#' @param map_file character (Picard MAP_FILE)
#' @param zcall_thresholds_file character (Picard ZCALL_THRESHOLDS_FILE)
#' @param zcall_version character (Picard ZCALL_VERSION)
#' @param output character (Picard OUTPUT)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
merge_ped_into_vcf <- function(original_vcf, ped_file, map_file, zcall_thresholds_file, zcall_version, output, compression_level = NULL) {
  .bm_tool("MergePedIntoVcf", list(ORIGINAL_VCF = original_vcf, PED_FILE = ped_file, MAP_FILE = map_file, ZCALL_THRESHOLDS_FILE = zcall_thresholds_file, ZCALL_VERSION = zcall_version, OUTPUT = output, COMPRESSION_LEVEL = compression_level))
}

#' LiftOverIntervalList: one row per lifted interval (contig, start, end, strand, name),
#' sorted under the dictionary of SEQUENCE_DICTIONARY; OUTPUT gets the interval list and
#' REJECT the intervals no chain lifted. The command line exits 1 when any interval was
#' rejected.
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param sequence_dictionary character (Picard SEQUENCE_DICTIONARY)
#' @param chain character (Picard CHAIN)
#' @param min_liftover_pct numeric (Picard MIN_LIFTOVER_PCT)
#' @param reject character (Picard REJECT)
#' @param verbosity character (Picard VERBOSITY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
lift_over_interval_list <- function(input, output, sequence_dictionary, chain, min_liftover_pct = NULL, reject = NULL, verbosity = NULL) {
  .bm_tool("LiftOverIntervalList", list(INPUT = input, OUTPUT = output, SEQUENCE_DICTIONARY = sequence_dictionary, CHAIN = chain, MIN_LIFTOVER_PCT = min_liftover_pct, REJECT = reject, VERBOSITY = verbosity))
}

#' LiftoverVcf: no rows; OUTPUT gets the records of INPUT lifted over CHAIN onto
#' REFERENCE_SEQUENCE, sorted by the target dictionary, and REJECT the records that did
#' not lift, each with its reason as a filter.
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param chain character (Picard CHAIN)
#' @param reject character (Picard REJECT)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param warn_on_missing_contig logical (Picard WARN_ON_MISSING_CONTIG)
#' @param log_failed_intervals logical (Picard LOG_FAILED_INTERVALS)
#' @param write_original_position logical (Picard WRITE_ORIGINAL_POSITION)
#' @param write_original_alleles logical (Picard WRITE_ORIGINAL_ALLELES)
#' @param liftover_min_match numeric (Picard LIFTOVER_MIN_MATCH)
#' @param allow_missing_fields_in_header logical (Picard ALLOW_MISSING_FIELDS_IN_HEADER)
#' @param recover_swapped_ref_alt logical (Picard RECOVER_SWAPPED_REF_ALT)
#' @param tags_to_reverse character vector (Picard TAGS_TO_REVERSE)
#' @param tags_to_drop character vector (Picard TAGS_TO_DROP)
#' @param disable_sort logical (Picard DISABLE_SORT)
#' @param max_records_in_ram integer (Picard MAX_RECORDS_IN_RAM)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param tmp_dir character vector (Picard TMP_DIR)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @param verbosity character (Picard VERBOSITY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
liftover_vcf <- function(input, output, chain, reject, reference_sequence, warn_on_missing_contig = NULL, log_failed_intervals = NULL, write_original_position = NULL, write_original_alleles = NULL, liftover_min_match = NULL, allow_missing_fields_in_header = NULL, recover_swapped_ref_alt = NULL, tags_to_reverse = NULL, tags_to_drop = NULL, disable_sort = NULL, max_records_in_ram = NULL, create_index = NULL, compression_level = NULL, tmp_dir = NULL, validation_stringency = NULL, verbosity = NULL) {
  .bm_tool("LiftoverVcf", list(INPUT = input, OUTPUT = output, CHAIN = chain, REJECT = reject, REFERENCE_SEQUENCE = reference_sequence, WARN_ON_MISSING_CONTIG = warn_on_missing_contig, LOG_FAILED_INTERVALS = log_failed_intervals, WRITE_ORIGINAL_POSITION = write_original_position, WRITE_ORIGINAL_ALLELES = write_original_alleles, LIFTOVER_MIN_MATCH = liftover_min_match, ALLOW_MISSING_FIELDS_IN_HEADER = allow_missing_fields_in_header, RECOVER_SWAPPED_REF_ALT = recover_swapped_ref_alt, TAGS_TO_REVERSE = tags_to_reverse, TAGS_TO_DROP = tags_to_drop, DISABLE_SORT = disable_sort, MAX_RECORDS_IN_RAM = max_records_in_ram, CREATE_INDEX = create_index, COMPRESSION_LEVEL = compression_level, TMP_DIR = tmp_dir, VALIDATION_STRINGENCY = validation_stringency, VERBOSITY = verbosity))
}

#' VcfFormatConverter: writes OUTPUT: every record of a VCF, bgzip VCF or BCF in the
#' format of the output name (.bcf is a BCF 2.1, .vcf and .vcf.gz are VCF text), with an
#' index beside it. Returns one row: the records written.
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param require_index logical (Picard REQUIRE_INDEX)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
vcf_format_converter <- function(input, output, require_index = NULL, create_index = NULL, compression_level = NULL, validation_stringency = NULL) {
  .bm_tool("VcfFormatConverter", list(INPUT = input, OUTPUT = output, REQUIRE_INDEX = require_index, CREATE_INDEX = create_index, COMPRESSION_LEVEL = compression_level, VALIDATION_STRINGENCY = validation_stringency))
}

#' ExtractSequences: writes the bases of each interval of an interval list as a FASTA
#' record named by the interval, in file order, a negative-strand interval
#' reverse-complemented (ACGT only), wrapped every LINE_LENGTH bases. Returns one row: the
#' number of sequences written.
#' @param interval_list character (Picard INTERVAL_LIST)
#' @param output character (Picard OUTPUT)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param line_length integer (Picard LINE_LENGTH)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
extract_sequences <- function(interval_list, output, reference_sequence, line_length = NULL) {
  .bm_tool("ExtractSequences", list(INTERVAL_LIST = interval_list, OUTPUT = output, REFERENCE_SEQUENCE = reference_sequence, LINE_LENGTH = line_length))
}

#' SortGff: writes OUTPUT: the GFF3 features of INPUT sorted by contig
#' (SEQUENCE_DICTIONARY order, else by name) and start, ties in Picard's order, after the
#' comments and sequence regions, with ### where no later feature links to an earlier one.
#' Returns one row: the features written.
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param sequence_dictionary character (Picard SEQUENCE_DICTIONARY)
#' @param nrecordsinmemory integer (Picard nRecordsInMemory)
#' @param tmp_dir character vector (Picard TMP_DIR)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
sort_gff <- function(input, output, sequence_dictionary = NULL, nrecordsinmemory = NULL, tmp_dir = NULL) {
  .bm_tool("SortGff", list(INPUT = input, OUTPUT = output, SEQUENCE_DICTIONARY = sequence_dictionary, nRecordsInMemory = nrecordsinmemory, TMP_DIR = tmp_dir))
}

#' FastqToSam: no rows; OUTPUT gets one unaligned record per FASTQ record (two per pair
#' with FASTQ2) under @HD, one @RG line and the COMMENT lines, in SORT_ORDER: a BAM, SAM
#' text for a name ending in .sam, or a CRAM for one ending in .cram.
#' @param fastq character (Picard FASTQ)
#' @param output character (Picard OUTPUT)
#' @param sample_name character (Picard SAMPLE_NAME)
#' @param fastq2 character (Picard FASTQ2)
#' @param use_sequential_fastqs logical (Picard USE_SEQUENTIAL_FASTQS)
#' @param quality_format character (Picard QUALITY_FORMAT)
#' @param read_group_name character (Picard READ_GROUP_NAME)
#' @param library_name character (Picard LIBRARY_NAME)
#' @param platform_unit character (Picard PLATFORM_UNIT)
#' @param platform character (Picard PLATFORM)
#' @param sequencing_center character (Picard SEQUENCING_CENTER)
#' @param predicted_insert_size integer (Picard PREDICTED_INSERT_SIZE)
#' @param program_group character (Picard PROGRAM_GROUP)
#' @param platform_model character (Picard PLATFORM_MODEL)
#' @param comment character vector (Picard COMMENT)
#' @param description character (Picard DESCRIPTION)
#' @param run_date character (Picard RUN_DATE)
#' @param sort_order character (Picard SORT_ORDER)
#' @param min_q integer (Picard MIN_Q)
#' @param max_q integer (Picard MAX_Q)
#' @param allow_and_ignore_empty_lines logical (Picard ALLOW_AND_IGNORE_EMPTY_LINES)
#' @param allow_empty_fastq logical (Picard ALLOW_EMPTY_FASTQ)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param create_md5_file logical (Picard CREATE_MD5_FILE)
#' @param max_records_in_ram integer (Picard MAX_RECORDS_IN_RAM)
#' @param tmp_dir character vector (Picard TMP_DIR)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
fastq_to_sam <- function(fastq, output, sample_name, fastq2 = NULL, use_sequential_fastqs = NULL, quality_format = NULL, read_group_name = NULL, library_name = NULL, platform_unit = NULL, platform = NULL, sequencing_center = NULL, predicted_insert_size = NULL, program_group = NULL, platform_model = NULL, comment = NULL, description = NULL, run_date = NULL, sort_order = NULL, min_q = NULL, max_q = NULL, allow_and_ignore_empty_lines = NULL, allow_empty_fastq = NULL, compression_level = NULL, create_index = NULL, create_md5_file = NULL, max_records_in_ram = NULL, tmp_dir = NULL, reference_sequence = NULL) {
  .bm_tool("FastqToSam", list(FASTQ = fastq, OUTPUT = output, SAMPLE_NAME = sample_name, FASTQ2 = fastq2, USE_SEQUENTIAL_FASTQS = use_sequential_fastqs, QUALITY_FORMAT = quality_format, READ_GROUP_NAME = read_group_name, LIBRARY_NAME = library_name, PLATFORM_UNIT = platform_unit, PLATFORM = platform, SEQUENCING_CENTER = sequencing_center, PREDICTED_INSERT_SIZE = predicted_insert_size, PROGRAM_GROUP = program_group, PLATFORM_MODEL = platform_model, COMMENT = comment, DESCRIPTION = description, RUN_DATE = run_date, SORT_ORDER = sort_order, MIN_Q = min_q, MAX_Q = max_q, ALLOW_AND_IGNORE_EMPTY_LINES = allow_and_ignore_empty_lines, ALLOW_EMPTY_FASTQ = allow_empty_fastq, COMPRESSION_LEVEL = compression_level, CREATE_INDEX = create_index, CREATE_MD5_FILE = create_md5_file, MAX_RECORDS_IN_RAM = max_records_in_ram, TMP_DIR = tmp_dir, REFERENCE_SEQUENCE = reference_sequence))
}

#' SamToFastq: no rows; FASTQ (and SECOND_END_FASTQ, UNPAIRED_FASTQ), or a FASTQ per read
#' group in OUTPUT_DIR, gets the reads of a SAM, BAM or CRAM, pairs as /1 and /2.
#' @param input character (Picard INPUT)
#' @param output character (Picard FASTQ)
#' @param second_end_fastq character (Picard SECOND_END_FASTQ)
#' @param unpaired_fastq character (Picard UNPAIRED_FASTQ)
#' @param output_per_rg logical (Picard OUTPUT_PER_RG)
#' @param compress_outputs_per_rg logical (Picard COMPRESS_OUTPUTS_PER_RG)
#' @param rg_tag character (Picard RG_TAG)
#' @param output_dir character (Picard OUTPUT_DIR)
#' @param re_reverse logical (Picard RE_REVERSE)
#' @param interleave logical (Picard INTERLEAVE)
#' @param include_non_pf_reads logical (Picard INCLUDE_NON_PF_READS)
#' @param clipping_attribute character (Picard CLIPPING_ATTRIBUTE)
#' @param clipping_action character (Picard CLIPPING_ACTION)
#' @param clipping_min_length integer (Picard CLIPPING_MIN_LENGTH)
#' @param read1_trim integer (Picard READ1_TRIM)
#' @param read1_max_bases_to_write integer (Picard READ1_MAX_BASES_TO_WRITE)
#' @param read2_trim integer (Picard READ2_TRIM)
#' @param read2_max_bases_to_write integer (Picard READ2_MAX_BASES_TO_WRITE)
#' @param quality integer (Picard QUALITY)
#' @param include_non_primary_alignments logical (Picard INCLUDE_NON_PRIMARY_ALIGNMENTS)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param create_md5_file logical (Picard CREATE_MD5_FILE)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
sam_to_fastq <- function(input, output = NULL, second_end_fastq = NULL, unpaired_fastq = NULL, output_per_rg = NULL, compress_outputs_per_rg = NULL, rg_tag = NULL, output_dir = NULL, re_reverse = NULL, interleave = NULL, include_non_pf_reads = NULL, clipping_attribute = NULL, clipping_action = NULL, clipping_min_length = NULL, read1_trim = NULL, read1_max_bases_to_write = NULL, read2_trim = NULL, read2_max_bases_to_write = NULL, quality = NULL, include_non_primary_alignments = NULL, compression_level = NULL, create_md5_file = NULL, validation_stringency = NULL, reference_sequence = NULL) {
  .bm_tool("SamToFastq", list(INPUT = input, FASTQ = output, SECOND_END_FASTQ = second_end_fastq, UNPAIRED_FASTQ = unpaired_fastq, OUTPUT_PER_RG = output_per_rg, COMPRESS_OUTPUTS_PER_RG = compress_outputs_per_rg, RG_TAG = rg_tag, OUTPUT_DIR = output_dir, RE_REVERSE = re_reverse, INTERLEAVE = interleave, INCLUDE_NON_PF_READS = include_non_pf_reads, CLIPPING_ATTRIBUTE = clipping_attribute, CLIPPING_ACTION = clipping_action, CLIPPING_MIN_LENGTH = clipping_min_length, READ1_TRIM = read1_trim, READ1_MAX_BASES_TO_WRITE = read1_max_bases_to_write, READ2_TRIM = read2_trim, READ2_MAX_BASES_TO_WRITE = read2_max_bases_to_write, QUALITY = quality, INCLUDE_NON_PRIMARY_ALIGNMENTS = include_non_primary_alignments, COMPRESSION_LEVEL = compression_level, CREATE_MD5_FILE = create_md5_file, VALIDATION_STRINGENCY = validation_stringency, REFERENCE_SEQUENCE = reference_sequence))
}

#' RevertSam: no rows; OUTPUT gets every primary record unaligned: QUAL restored from OQ,
#' the duplicate flag cleared, reverse-strand reads reverse complemented, no placement,
#' CIGAR or mate, hard clips restored from XB and XQ, the alignment tags cleared, in
#' SORT_ORDER (default queryname): a BAM, SAM text for a name ending in .sam, or a CRAM
#' (with REFERENCE_SEQUENCE) for one ending in .cram. With OUTPUT_BY_READGROUP, one file
#' per read group.
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param output_map character (Picard OUTPUT_MAP)
#' @param output_by_readgroup logical (Picard OUTPUT_BY_READGROUP)
#' @param output_by_readgroup_file_format character (Picard OUTPUT_BY_READGROUP_FILE_FORMAT)
#' @param sort_order character (Picard SORT_ORDER)
#' @param restore_original_qualities logical (Picard RESTORE_ORIGINAL_QUALITIES)
#' @param remove_duplicate_information logical (Picard REMOVE_DUPLICATE_INFORMATION)
#' @param remove_alignment_information logical (Picard REMOVE_ALIGNMENT_INFORMATION)
#' @param attribute_to_clear character vector (Picard ATTRIBUTE_TO_CLEAR)
#' @param attribute_to_reverse character vector (Picard ATTRIBUTE_TO_REVERSE)
#' @param attribute_to_reverse_complement character vector (Picard ATTRIBUTE_TO_REVERSE_COMPLEMENT)
#' @param restore_hardclips logical (Picard RESTORE_HARDCLIPS)
#' @param sanitize logical (Picard SANITIZE)
#' @param max_discard_fraction numeric (Picard MAX_DISCARD_FRACTION)
#' @param keep_first_duplicate logical (Picard KEEP_FIRST_DUPLICATE)
#' @param sample_alias character (Picard SAMPLE_ALIAS)
#' @param library_name character (Picard LIBRARY_NAME)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param create_md5_file logical (Picard CREATE_MD5_FILE)
#' @param max_records_in_ram integer (Picard MAX_RECORDS_IN_RAM)
#' @param tmp_dir character vector (Picard TMP_DIR)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
revert_sam <- function(input, output = NULL, output_map = NULL, output_by_readgroup = NULL, output_by_readgroup_file_format = NULL, sort_order = NULL, restore_original_qualities = NULL, remove_duplicate_information = NULL, remove_alignment_information = NULL, attribute_to_clear = NULL, attribute_to_reverse = NULL, attribute_to_reverse_complement = NULL, restore_hardclips = NULL, sanitize = NULL, max_discard_fraction = NULL, keep_first_duplicate = NULL, sample_alias = NULL, library_name = NULL, compression_level = NULL, create_index = NULL, create_md5_file = NULL, max_records_in_ram = NULL, tmp_dir = NULL, reference_sequence = NULL, validation_stringency = NULL) {
  .bm_tool("RevertSam", list(INPUT = input, OUTPUT = output, OUTPUT_MAP = output_map, OUTPUT_BY_READGROUP = output_by_readgroup, OUTPUT_BY_READGROUP_FILE_FORMAT = output_by_readgroup_file_format, SORT_ORDER = sort_order, RESTORE_ORIGINAL_QUALITIES = restore_original_qualities, REMOVE_DUPLICATE_INFORMATION = remove_duplicate_information, REMOVE_ALIGNMENT_INFORMATION = remove_alignment_information, ATTRIBUTE_TO_CLEAR = attribute_to_clear, ATTRIBUTE_TO_REVERSE = attribute_to_reverse, ATTRIBUTE_TO_REVERSE_COMPLEMENT = attribute_to_reverse_complement, RESTORE_HARDCLIPS = restore_hardclips, SANITIZE = sanitize, MAX_DISCARD_FRACTION = max_discard_fraction, KEEP_FIRST_DUPLICATE = keep_first_duplicate, SAMPLE_ALIAS = sample_alias, LIBRARY_NAME = library_name, COMPRESSION_LEVEL = compression_level, CREATE_INDEX = create_index, CREATE_MD5_FILE = create_md5_file, MAX_RECORDS_IN_RAM = max_records_in_ram, TMP_DIR = tmp_dir, REFERENCE_SEQUENCE = reference_sequence, VALIDATION_STRINGENCY = validation_stringency))
}

#' SamToFastqWithTags: no rows; the FASTQ files of SamToFastq, and one FASTQ per
#' SEQUENCE_TAG_GROUP whose bases are the values of its tags and whose qualities those of
#' QUALITY_TAG_GROUP.
#' @param input character (Picard INPUT)
#' @param output character (Picard FASTQ)
#' @param second_end_fastq character (Picard SECOND_END_FASTQ)
#' @param unpaired_fastq character (Picard UNPAIRED_FASTQ)
#' @param output_per_rg logical (Picard OUTPUT_PER_RG)
#' @param compress_outputs_per_rg logical (Picard COMPRESS_OUTPUTS_PER_RG)
#' @param rg_tag character (Picard RG_TAG)
#' @param output_dir character (Picard OUTPUT_DIR)
#' @param re_reverse logical (Picard RE_REVERSE)
#' @param interleave logical (Picard INTERLEAVE)
#' @param include_non_pf_reads logical (Picard INCLUDE_NON_PF_READS)
#' @param clipping_attribute character (Picard CLIPPING_ATTRIBUTE)
#' @param clipping_action character (Picard CLIPPING_ACTION)
#' @param clipping_min_length integer (Picard CLIPPING_MIN_LENGTH)
#' @param read1_trim integer (Picard READ1_TRIM)
#' @param read1_max_bases_to_write integer (Picard READ1_MAX_BASES_TO_WRITE)
#' @param read2_trim integer (Picard READ2_TRIM)
#' @param read2_max_bases_to_write integer (Picard READ2_MAX_BASES_TO_WRITE)
#' @param quality integer (Picard QUALITY)
#' @param include_non_primary_alignments logical (Picard INCLUDE_NON_PRIMARY_ALIGNMENTS)
#' @param sequence_tag_group character vector (Picard SEQUENCE_TAG_GROUP)
#' @param quality_tag_group character vector (Picard QUALITY_TAG_GROUP)
#' @param tag_group_seperator character vector (Picard TAG_GROUP_SEPERATOR)
#' @param compress_outputs_per_tag_group logical (Picard COMPRESS_OUTPUTS_PER_TAG_GROUP)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param create_md5_file logical (Picard CREATE_MD5_FILE)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
sam_to_fastq_with_tags <- function(input, output = NULL, second_end_fastq = NULL, unpaired_fastq = NULL, output_per_rg = NULL, compress_outputs_per_rg = NULL, rg_tag = NULL, output_dir = NULL, re_reverse = NULL, interleave = NULL, include_non_pf_reads = NULL, clipping_attribute = NULL, clipping_action = NULL, clipping_min_length = NULL, read1_trim = NULL, read1_max_bases_to_write = NULL, read2_trim = NULL, read2_max_bases_to_write = NULL, quality = NULL, include_non_primary_alignments = NULL, sequence_tag_group = NULL, quality_tag_group = NULL, tag_group_seperator = NULL, compress_outputs_per_tag_group = NULL, compression_level = NULL, create_md5_file = NULL, validation_stringency = NULL, reference_sequence = NULL) {
  .bm_tool("SamToFastqWithTags", list(INPUT = input, FASTQ = output, SECOND_END_FASTQ = second_end_fastq, UNPAIRED_FASTQ = unpaired_fastq, OUTPUT_PER_RG = output_per_rg, COMPRESS_OUTPUTS_PER_RG = compress_outputs_per_rg, RG_TAG = rg_tag, OUTPUT_DIR = output_dir, RE_REVERSE = re_reverse, INTERLEAVE = interleave, INCLUDE_NON_PF_READS = include_non_pf_reads, CLIPPING_ATTRIBUTE = clipping_attribute, CLIPPING_ACTION = clipping_action, CLIPPING_MIN_LENGTH = clipping_min_length, READ1_TRIM = read1_trim, READ1_MAX_BASES_TO_WRITE = read1_max_bases_to_write, READ2_TRIM = read2_trim, READ2_MAX_BASES_TO_WRITE = read2_max_bases_to_write, QUALITY = quality, INCLUDE_NON_PRIMARY_ALIGNMENTS = include_non_primary_alignments, SEQUENCE_TAG_GROUP = sequence_tag_group, QUALITY_TAG_GROUP = quality_tag_group, TAG_GROUP_SEPERATOR = tag_group_seperator, COMPRESS_OUTPUTS_PER_TAG_GROUP = compress_outputs_per_tag_group, COMPRESSION_LEVEL = compression_level, CREATE_MD5_FILE = create_md5_file, VALIDATION_STRINGENCY = validation_stringency, REFERENCE_SEQUENCE = reference_sequence))
}

#' BamToBfq: no rows; ANALYSIS_DIR gets <prefix><chunk>.<end>.bfq, a gzip file of binary
#' fastq records (name, base count, one byte per base: base << 6 | quality), a new chunk
#' every READ_CHUNK_SIZE reads or pairs.
#' @param input character (Picard INPUT)
#' @param analysis_dir character (Picard ANALYSIS_DIR)
#' @param flowcell_barcode character (Picard FLOWCELL_BARCODE)
#' @param lane integer (Picard LANE)
#' @param output_file_prefix character (Picard OUTPUT_FILE_PREFIX)
#' @param reads_to_align integer (Picard READS_TO_ALIGN)
#' @param read_chunk_size integer (Picard READ_CHUNK_SIZE)
#' @param paired_run logical (Picard PAIRED_RUN)
#' @param run_barcode character (Picard RUN_BARCODE)
#' @param read_name_prefix character (Picard READ_NAME_PREFIX)
#' @param include_non_pf_reads logical (Picard INCLUDE_NON_PF_READS)
#' @param clip_adapters logical (Picard CLIP_ADAPTERS)
#' @param bases_to_write integer (Picard BASES_TO_WRITE)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
bam_to_bfq <- function(input, analysis_dir, flowcell_barcode = NULL, lane = NULL, output_file_prefix = NULL, reads_to_align = NULL, read_chunk_size = NULL, paired_run, run_barcode = NULL, read_name_prefix = NULL, include_non_pf_reads = NULL, clip_adapters = NULL, bases_to_write = NULL, compression_level = NULL, reference_sequence = NULL, validation_stringency = NULL) {
  .bm_tool("BamToBfq", list(INPUT = input, ANALYSIS_DIR = analysis_dir, FLOWCELL_BARCODE = flowcell_barcode, LANE = lane, OUTPUT_FILE_PREFIX = output_file_prefix, READS_TO_ALIGN = reads_to_align, READ_CHUNK_SIZE = read_chunk_size, PAIRED_RUN = paired_run, RUN_BARCODE = run_barcode, READ_NAME_PREFIX = read_name_prefix, INCLUDE_NON_PF_READS = include_non_pf_reads, CLIP_ADAPTERS = clip_adapters, BASES_TO_WRITE = bases_to_write, COMPRESSION_LEVEL = compression_level, REFERENCE_SEQUENCE = reference_sequence, VALIDATION_STRINGENCY = validation_stringency))
}

#' MarkIlluminaAdapters: the clipped_bases histogram (read length less XT plus one, by
#' read_count) of the reads given an XT tag; OUTPUT, when given, gets every record with
#' XT:i set to the 1-based position of the first adapter base, as Picard's
#' MarkIlluminaAdapters does.
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param metrics character (Picard METRICS)
#' @param min_match_bases_se integer (Picard MIN_MATCH_BASES_SE)
#' @param min_match_bases_pe integer (Picard MIN_MATCH_BASES_PE)
#' @param max_error_rate_se numeric (Picard MAX_ERROR_RATE_SE)
#' @param max_error_rate_pe numeric (Picard MAX_ERROR_RATE_PE)
#' @param adapters character vector (Picard ADAPTERS)
#' @param five_prime_adapter character (Picard FIVE_PRIME_ADAPTER)
#' @param three_prime_adapter character (Picard THREE_PRIME_ADAPTER)
#' @param adapter_truncation_length integer (Picard ADAPTER_TRUNCATION_LENGTH)
#' @param prune_adapter_list_after_this_many_adapters_seen integer (Picard PRUNE_ADAPTER_LIST_AFTER_THIS_MANY_ADAPTERS_SEEN)
#' @param num_adapters_to_keep integer (Picard NUM_ADAPTERS_TO_KEEP)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param create_md5_file logical (Picard CREATE_MD5_FILE)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
mark_illumina_adapters <- function(input, output = NULL, metrics, min_match_bases_se = NULL, min_match_bases_pe = NULL, max_error_rate_se = NULL, max_error_rate_pe = NULL, adapters = NULL, five_prime_adapter = NULL, three_prime_adapter = NULL, adapter_truncation_length = NULL, prune_adapter_list_after_this_many_adapters_seen = NULL, num_adapters_to_keep = NULL, compression_level = NULL, create_index = NULL, create_md5_file = NULL, reference_sequence = NULL, validation_stringency = NULL) {
  .bm_tool("MarkIlluminaAdapters", list(INPUT = input, OUTPUT = output, METRICS = metrics, MIN_MATCH_BASES_SE = min_match_bases_se, MIN_MATCH_BASES_PE = min_match_bases_pe, MAX_ERROR_RATE_SE = max_error_rate_se, MAX_ERROR_RATE_PE = max_error_rate_pe, ADAPTERS = adapters, FIVE_PRIME_ADAPTER = five_prime_adapter, THREE_PRIME_ADAPTER = three_prime_adapter, ADAPTER_TRUNCATION_LENGTH = adapter_truncation_length, PRUNE_ADAPTER_LIST_AFTER_THIS_MANY_ADAPTERS_SEEN = prune_adapter_list_after_this_many_adapters_seen, NUM_ADAPTERS_TO_KEEP = num_adapters_to_keep, COMPRESSION_LEVEL = compression_level, CREATE_INDEX = create_index, CREATE_MD5_FILE = create_md5_file, REFERENCE_SEQUENCE = reference_sequence, VALIDATION_STRINGENCY = validation_stringency))
}

#' MergeBamAlignment: no rows; OUTPUT gets the reads of UNMAPPED_BAM with the alignments
#' of ALIGNED_BAM (or READ1_ALIGNED_BAM and READ2_ALIGNED_BAM) matched by read name, the
#' uBAM's tags and read groups kept, adapters clipped from XT, overlapping mates clipped,
#' mate fields set, and NM, MD and UQ recomputed on coordinate output: a BAM, SAM text for
#' a name ending in .sam, or a CRAM for one ending in .cram.
#' @param unmapped_bam character (Picard UNMAPPED_BAM)
#' @param output character (Picard OUTPUT)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param aligned_bam character vector (Picard ALIGNED_BAM)
#' @param read1_aligned_bam character vector (Picard READ1_ALIGNED_BAM)
#' @param read2_aligned_bam character vector (Picard READ2_ALIGNED_BAM)
#' @param program_record_id character (Picard PROGRAM_RECORD_ID)
#' @param program_group_version character (Picard PROGRAM_GROUP_VERSION)
#' @param program_group_command_line character (Picard PROGRAM_GROUP_COMMAND_LINE)
#' @param program_group_name character (Picard PROGRAM_GROUP_NAME)
#' @param jump_size integer (Picard JUMP_SIZE)
#' @param clip_adapters logical (Picard CLIP_ADAPTERS)
#' @param is_bisulfite_sequence logical (Picard IS_BISULFITE_SEQUENCE)
#' @param aligned_reads_only logical (Picard ALIGNED_READS_ONLY)
#' @param max_insertions_or_deletions integer (Picard MAX_INSERTIONS_OR_DELETIONS)
#' @param attributes_to_retain character vector (Picard ATTRIBUTES_TO_RETAIN)
#' @param attributes_to_remove character vector (Picard ATTRIBUTES_TO_REMOVE)
#' @param attributes_to_reverse character vector (Picard ATTRIBUTES_TO_REVERSE)
#' @param attributes_to_reverse_complement character vector (Picard ATTRIBUTES_TO_REVERSE_COMPLEMENT)
#' @param read1_trim integer (Picard READ1_TRIM)
#' @param read2_trim integer (Picard READ2_TRIM)
#' @param expected_orientations character vector (Picard EXPECTED_ORIENTATIONS)
#' @param aligner_proper_pair_flags logical (Picard ALIGNER_PROPER_PAIR_FLAGS)
#' @param sort_order character (Picard SORT_ORDER)
#' @param primary_alignment_strategy character (Picard PRIMARY_ALIGNMENT_STRATEGY)
#' @param clip_overlapping_reads logical (Picard CLIP_OVERLAPPING_READS)
#' @param hard_clip_overlapping_reads logical (Picard HARD_CLIP_OVERLAPPING_READS)
#' @param include_secondary_alignments logical (Picard INCLUDE_SECONDARY_ALIGNMENTS)
#' @param add_mate_cigar logical (Picard ADD_MATE_CIGAR)
#' @param unmap_contaminant_reads logical (Picard UNMAP_CONTAMINANT_READS)
#' @param min_unclipped_bases integer (Picard MIN_UNCLIPPED_BASES)
#' @param matching_dictionary_tags character vector (Picard MATCHING_DICTIONARY_TAGS)
#' @param unmapped_read_strategy character (Picard UNMAPPED_READ_STRATEGY)
#' @param add_pg_tag_to_reads logical (Picard ADD_PG_TAG_TO_READS)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param create_md5_file logical (Picard CREATE_MD5_FILE)
#' @param max_records_in_ram integer (Picard MAX_RECORDS_IN_RAM)
#' @param tmp_dir character vector (Picard TMP_DIR)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
merge_bam_alignment <- function(unmapped_bam, output, reference_sequence, aligned_bam = NULL, read1_aligned_bam = NULL, read2_aligned_bam = NULL, program_record_id = NULL, program_group_version = NULL, program_group_command_line = NULL, program_group_name = NULL, jump_size = NULL, clip_adapters = NULL, is_bisulfite_sequence = NULL, aligned_reads_only = NULL, max_insertions_or_deletions = NULL, attributes_to_retain = NULL, attributes_to_remove = NULL, attributes_to_reverse = NULL, attributes_to_reverse_complement = NULL, read1_trim = NULL, read2_trim = NULL, expected_orientations = NULL, aligner_proper_pair_flags = NULL, sort_order = NULL, primary_alignment_strategy = NULL, clip_overlapping_reads = NULL, hard_clip_overlapping_reads = NULL, include_secondary_alignments = NULL, add_mate_cigar = NULL, unmap_contaminant_reads = NULL, min_unclipped_bases = NULL, matching_dictionary_tags = NULL, unmapped_read_strategy = NULL, add_pg_tag_to_reads = NULL, compression_level = NULL, create_index = NULL, create_md5_file = NULL, max_records_in_ram = NULL, tmp_dir = NULL, validation_stringency = NULL) {
  .bm_tool("MergeBamAlignment", list(UNMAPPED_BAM = unmapped_bam, OUTPUT = output, REFERENCE_SEQUENCE = reference_sequence, ALIGNED_BAM = aligned_bam, READ1_ALIGNED_BAM = read1_aligned_bam, READ2_ALIGNED_BAM = read2_aligned_bam, PROGRAM_RECORD_ID = program_record_id, PROGRAM_GROUP_VERSION = program_group_version, PROGRAM_GROUP_COMMAND_LINE = program_group_command_line, PROGRAM_GROUP_NAME = program_group_name, JUMP_SIZE = jump_size, CLIP_ADAPTERS = clip_adapters, IS_BISULFITE_SEQUENCE = is_bisulfite_sequence, ALIGNED_READS_ONLY = aligned_reads_only, MAX_INSERTIONS_OR_DELETIONS = max_insertions_or_deletions, ATTRIBUTES_TO_RETAIN = attributes_to_retain, ATTRIBUTES_TO_REMOVE = attributes_to_remove, ATTRIBUTES_TO_REVERSE = attributes_to_reverse, ATTRIBUTES_TO_REVERSE_COMPLEMENT = attributes_to_reverse_complement, READ1_TRIM = read1_trim, READ2_TRIM = read2_trim, EXPECTED_ORIENTATIONS = expected_orientations, ALIGNER_PROPER_PAIR_FLAGS = aligner_proper_pair_flags, SORT_ORDER = sort_order, PRIMARY_ALIGNMENT_STRATEGY = primary_alignment_strategy, CLIP_OVERLAPPING_READS = clip_overlapping_reads, HARD_CLIP_OVERLAPPING_READS = hard_clip_overlapping_reads, INCLUDE_SECONDARY_ALIGNMENTS = include_secondary_alignments, ADD_MATE_CIGAR = add_mate_cigar, UNMAP_CONTAMINANT_READS = unmap_contaminant_reads, MIN_UNCLIPPED_BASES = min_unclipped_bases, MATCHING_DICTIONARY_TAGS = matching_dictionary_tags, UNMAPPED_READ_STRATEGY = unmapped_read_strategy, ADD_PG_TAG_TO_READS = add_pg_tag_to_reads, COMPRESSION_LEVEL = compression_level, CREATE_INDEX = create_index, CREATE_MD5_FILE = create_md5_file, MAX_RECORDS_IN_RAM = max_records_in_ram, TMP_DIR = tmp_dir, VALIDATION_STRINGENCY = validation_stringency))
}

#' MarkDuplicatesWithMateCigar: one row per library (DuplicationMetrics) plus the set_size
#' histograms; OUTPUT gets every record in input order with the duplicate flag set or
#' cleared, each end decided at its own 5' position with the mate's from MC; METRICS_FILE
#' the metrics.
#' @param input character vector (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param metrics_file character (Picard METRICS_FILE)
#' @param minimum_distance integer (Picard MINIMUM_DISTANCE)
#' @param skip_pairs_with_no_mate_cigar logical (Picard SKIP_PAIRS_WITH_NO_MATE_CIGAR)
#' @param block_size integer (Picard BLOCK_SIZE)
#' @param max_records_in_ram integer (Picard MAX_RECORDS_IN_RAM)
#' @param tmp_dir character vector (Picard TMP_DIR)
#' @param remove_duplicates logical (Picard REMOVE_DUPLICATES)
#' @param assume_sorted logical (Picard ASSUME_SORTED)
#' @param assume_sort_order character (Picard ASSUME_SORT_ORDER)
#' @param duplicate_scoring_strategy character (Picard DUPLICATE_SCORING_STRATEGY)
#' @param program_record_id character (Picard PROGRAM_RECORD_ID)
#' @param program_group_version character (Picard PROGRAM_GROUP_VERSION)
#' @param program_group_command_line character (Picard PROGRAM_GROUP_COMMAND_LINE)
#' @param program_group_name character (Picard PROGRAM_GROUP_NAME)
#' @param add_pg_tag_to_reads logical (Picard ADD_PG_TAG_TO_READS)
#' @param comment character vector (Picard COMMENT)
#' @param read_name_regex character (Picard READ_NAME_REGEX)
#' @param optical_duplicate_pixel_distance integer (Picard OPTICAL_DUPLICATE_PIXEL_DISTANCE)
#' @param max_optical_duplicate_set_size integer (Picard MAX_OPTICAL_DUPLICATE_SET_SIZE)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param create_md5_file logical (Picard CREATE_MD5_FILE)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
mark_duplicates_with_mate_cigar <- function(input, output, metrics_file, minimum_distance = NULL, skip_pairs_with_no_mate_cigar = NULL, block_size = NULL, max_records_in_ram = NULL, tmp_dir = NULL, remove_duplicates = NULL, assume_sorted = NULL, assume_sort_order = NULL, duplicate_scoring_strategy = NULL, program_record_id = NULL, program_group_version = NULL, program_group_command_line = NULL, program_group_name = NULL, add_pg_tag_to_reads = NULL, comment = NULL, read_name_regex = NULL, optical_duplicate_pixel_distance = NULL, max_optical_duplicate_set_size = NULL, compression_level = NULL, create_index = NULL, create_md5_file = NULL, reference_sequence = NULL, validation_stringency = NULL) {
  .bm_tool("MarkDuplicatesWithMateCigar", list(INPUT = input, OUTPUT = output, METRICS_FILE = metrics_file, MINIMUM_DISTANCE = minimum_distance, SKIP_PAIRS_WITH_NO_MATE_CIGAR = skip_pairs_with_no_mate_cigar, BLOCK_SIZE = block_size, MAX_RECORDS_IN_RAM = max_records_in_ram, TMP_DIR = tmp_dir, REMOVE_DUPLICATES = remove_duplicates, ASSUME_SORTED = assume_sorted, ASSUME_SORT_ORDER = assume_sort_order, DUPLICATE_SCORING_STRATEGY = duplicate_scoring_strategy, PROGRAM_RECORD_ID = program_record_id, PROGRAM_GROUP_VERSION = program_group_version, PROGRAM_GROUP_COMMAND_LINE = program_group_command_line, PROGRAM_GROUP_NAME = program_group_name, ADD_PG_TAG_TO_READS = add_pg_tag_to_reads, COMMENT = comment, READ_NAME_REGEX = read_name_regex, OPTICAL_DUPLICATE_PIXEL_DISTANCE = optical_duplicate_pixel_distance, MAX_OPTICAL_DUPLICATE_SET_SIZE = max_optical_duplicate_set_size, COMPRESSION_LEVEL = compression_level, CREATE_INDEX = create_index, CREATE_MD5_FILE = create_md5_file, REFERENCE_SEQUENCE = reference_sequence, VALIDATION_STRINGENCY = validation_stringency))
}

#' SimpleMarkDuplicatesWithMateCigar: one row per library (DuplicationMetrics) plus the
#' set_size histograms; OUTPUT gets every record in coordinate order with the duplicate
#' flag of its duplicate set (htsjdk's DuplicateSetIterator over a duplicate-order sort);
#' METRICS_FILE the metrics.
#' @param input character vector (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param metrics_file character (Picard METRICS_FILE)
#' @param max_records_in_ram integer (Picard MAX_RECORDS_IN_RAM)
#' @param tmp_dir character vector (Picard TMP_DIR)
#' @param remove_duplicates logical (Picard REMOVE_DUPLICATES)
#' @param assume_sorted logical (Picard ASSUME_SORTED)
#' @param assume_sort_order character (Picard ASSUME_SORT_ORDER)
#' @param duplicate_scoring_strategy character (Picard DUPLICATE_SCORING_STRATEGY)
#' @param program_record_id character (Picard PROGRAM_RECORD_ID)
#' @param comment character vector (Picard COMMENT)
#' @param read_name_regex character (Picard READ_NAME_REGEX)
#' @param optical_duplicate_pixel_distance integer (Picard OPTICAL_DUPLICATE_PIXEL_DISTANCE)
#' @param max_optical_duplicate_set_size integer (Picard MAX_OPTICAL_DUPLICATE_SET_SIZE)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param create_md5_file logical (Picard CREATE_MD5_FILE)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
simple_mark_duplicates_with_mate_cigar <- function(input, output, metrics_file, max_records_in_ram = NULL, tmp_dir = NULL, remove_duplicates = NULL, assume_sorted = NULL, assume_sort_order = NULL, duplicate_scoring_strategy = NULL, program_record_id = NULL, comment = NULL, read_name_regex = NULL, optical_duplicate_pixel_distance = NULL, max_optical_duplicate_set_size = NULL, compression_level = NULL, create_index = NULL, create_md5_file = NULL, reference_sequence = NULL, validation_stringency = NULL) {
  .bm_tool("SimpleMarkDuplicatesWithMateCigar", list(INPUT = input, OUTPUT = output, METRICS_FILE = metrics_file, MAX_RECORDS_IN_RAM = max_records_in_ram, TMP_DIR = tmp_dir, REMOVE_DUPLICATES = remove_duplicates, ASSUME_SORTED = assume_sorted, ASSUME_SORT_ORDER = assume_sort_order, DUPLICATE_SCORING_STRATEGY = duplicate_scoring_strategy, PROGRAM_RECORD_ID = program_record_id, COMMENT = comment, READ_NAME_REGEX = read_name_regex, OPTICAL_DUPLICATE_PIXEL_DISTANCE = optical_duplicate_pixel_distance, MAX_OPTICAL_DUPLICATE_SET_SIZE = max_optical_duplicate_set_size, COMPRESSION_LEVEL = compression_level, CREATE_INDEX = create_index, CREATE_MD5_FILE = create_md5_file, REFERENCE_SEQUENCE = reference_sequence, VALIDATION_STRINGENCY = validation_stringency))
}

#' UmiAwareMarkDuplicatesWithMateCigar: one row per library (DuplicationMetrics) plus the
#' set_size histograms, and one UmiMetrics row per library in UMI_METRICS_FILE; OUTPUT
#' gets every record in coordinate order with the duplicate flag of its UMI family (each
#' duplicate set of SimpleMarkDuplicatesWithMateCigar cut where UMIs are more than
#' MAX_EDIT_DISTANCE_TO_JOIN apart); METRICS_FILE the metrics.
#' @param input character vector (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param metrics_file character (Picard METRICS_FILE)
#' @param umi_metrics_file character (Picard UMI_METRICS_FILE)
#' @param max_edit_distance_to_join integer (Picard MAX_EDIT_DISTANCE_TO_JOIN)
#' @param umi_tag_name character (Picard UMI_TAG_NAME)
#' @param allow_missing_umis logical (Picard ALLOW_MISSING_UMIS)
#' @param molecular_identifier_tag character (Picard MOLECULAR_IDENTIFIER_TAG)
#' @param duplex_umi logical (Picard DUPLEX_UMI)
#' @param max_records_in_ram integer (Picard MAX_RECORDS_IN_RAM)
#' @param tmp_dir character vector (Picard TMP_DIR)
#' @param remove_duplicates logical (Picard REMOVE_DUPLICATES)
#' @param assume_sorted logical (Picard ASSUME_SORTED)
#' @param assume_sort_order character (Picard ASSUME_SORT_ORDER)
#' @param duplicate_scoring_strategy character (Picard DUPLICATE_SCORING_STRATEGY)
#' @param program_record_id character (Picard PROGRAM_RECORD_ID)
#' @param comment character vector (Picard COMMENT)
#' @param read_name_regex character (Picard READ_NAME_REGEX)
#' @param optical_duplicate_pixel_distance integer (Picard OPTICAL_DUPLICATE_PIXEL_DISTANCE)
#' @param max_optical_duplicate_set_size integer (Picard MAX_OPTICAL_DUPLICATE_SET_SIZE)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param create_md5_file logical (Picard CREATE_MD5_FILE)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
umi_aware_mark_duplicates_with_mate_cigar <- function(input, output, metrics_file, umi_metrics_file, max_edit_distance_to_join = NULL, umi_tag_name = NULL, allow_missing_umis = NULL, molecular_identifier_tag = NULL, duplex_umi = NULL, max_records_in_ram = NULL, tmp_dir = NULL, remove_duplicates = NULL, assume_sorted = NULL, assume_sort_order = NULL, duplicate_scoring_strategy = NULL, program_record_id = NULL, comment = NULL, read_name_regex = NULL, optical_duplicate_pixel_distance = NULL, max_optical_duplicate_set_size = NULL, compression_level = NULL, create_index = NULL, create_md5_file = NULL, reference_sequence = NULL, validation_stringency = NULL) {
  .bm_tool("UmiAwareMarkDuplicatesWithMateCigar", list(INPUT = input, OUTPUT = output, METRICS_FILE = metrics_file, UMI_METRICS_FILE = umi_metrics_file, MAX_EDIT_DISTANCE_TO_JOIN = max_edit_distance_to_join, UMI_TAG_NAME = umi_tag_name, ALLOW_MISSING_UMIS = allow_missing_umis, MOLECULAR_IDENTIFIER_TAG = molecular_identifier_tag, DUPLEX_UMI = duplex_umi, MAX_RECORDS_IN_RAM = max_records_in_ram, TMP_DIR = tmp_dir, REMOVE_DUPLICATES = remove_duplicates, ASSUME_SORTED = assume_sorted, ASSUME_SORT_ORDER = assume_sort_order, DUPLICATE_SCORING_STRATEGY = duplicate_scoring_strategy, PROGRAM_RECORD_ID = program_record_id, COMMENT = comment, READ_NAME_REGEX = read_name_regex, OPTICAL_DUPLICATE_PIXEL_DISTANCE = optical_duplicate_pixel_distance, MAX_OPTICAL_DUPLICATE_SET_SIZE = max_optical_duplicate_set_size, COMPRESSION_LEVEL = compression_level, CREATE_INDEX = create_index, CREATE_MD5_FILE = create_md5_file, REFERENCE_SEQUENCE = reference_sequence, VALIDATION_STRINGENCY = validation_stringency))
}

#' CollectIndependentReplicateMetrics: one IndependentReplicateMetric row: how many reads
#' that look like duplicates are independent replicates, from sets of two and three reads
#' over the VCF's heterozygous sites, with three histograms and, with MATRIX_OUTPUT, the
#' UMI confusion matrix. Picard 3.5.0 marks this tool experimental.
#' @param input character (Picard INPUT)
#' @param vcf character (Picard VCF)
#' @param matrix_output character (Picard MATRIX_OUTPUT)
#' @param minimum_gq integer (Picard MINIMUM_GQ)
#' @param minimum_mq integer (Picard MINIMUM_MQ)
#' @param minimum_bq integer (Picard MINIMUM_BQ)
#' @param sample character (Picard SAMPLE)
#' @param stop_after integer (Picard STOP_AFTER)
#' @param barcode_tag character (Picard BARCODE_TAG)
#' @param barcode_bq character (Picard BARCODE_BQ)
#' @param minimum_barcode_bq integer (Picard MINIMUM_BARCODE_BQ)
#' @param filter_unpaired_reads logical (Picard FILTER_UNPAIRED_READS)
#' @param progress_step_interval integer (Picard PROGRESS_STEP_INTERVAL)
#' @param tmp_dir character vector (Picard TMP_DIR)
#' @param max_records_in_ram integer (Picard MAX_RECORDS_IN_RAM)
#' @param output character (Picard OUTPUT)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_independent_replicate_metrics <- function(input, vcf, matrix_output = NULL, minimum_gq = NULL, minimum_mq = NULL, minimum_bq = NULL, sample = NULL, stop_after = NULL, barcode_tag = NULL, barcode_bq = NULL, minimum_barcode_bq = NULL, filter_unpaired_reads = NULL, progress_step_interval = NULL, tmp_dir = NULL, max_records_in_ram = NULL, output = NULL, validation_stringency = NULL, reference_sequence = NULL) {
  .bm_tool("CollectIndependentReplicateMetrics", list(INPUT = input, VCF = vcf, MATRIX_OUTPUT = matrix_output, MINIMUM_GQ = minimum_gq, MINIMUM_MQ = minimum_mq, MINIMUM_BQ = minimum_bq, SAMPLE = sample, STOP_AFTER = stop_after, BARCODE_TAG = barcode_tag, BARCODE_BQ = barcode_bq, MINIMUM_BARCODE_BQ = minimum_barcode_bq, FILTER_UNPAIRED_READS = filter_unpaired_reads, PROGRESS_STEP_INTERVAL = progress_step_interval, TMP_DIR = tmp_dir, MAX_RECORDS_IN_RAM = max_records_in_ram, OUTPUT = output, VALIDATION_STRINGENCY = validation_stringency, REFERENCE_SEQUENCE = reference_sequence))
}

#' ConvertHaplotypeDatabaseToVcf: writes OUTPUT: the haplotype map INPUT (text or VCF
#' form) as the VCF form against REFERENCE_SEQUENCE, one record per SNP, blocks of two
#' SNPs or more phased with PS the block's first position, with an index beside it.
#' Returns no rows.
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
convert_haplotype_database_to_vcf <- function(input, output, reference_sequence, compression_level = NULL) {
  .bm_tool("ConvertHaplotypeDatabaseToVcf", list(INPUT = input, OUTPUT = output, REFERENCE_SEQUENCE = reference_sequence, COMPRESSION_LEVEL = compression_level))
}

#' LiftOverHaplotypeMap: writes OUTPUT: the haplotype map INPUT (text or VCF form) lifted
#' SNP by SNP through CHAIN onto the dictionary of SEQUENCE_DICTIONARY, as the text form;
#' alleles, MAF and panels kept, each block's anchor its lowest lifted SNP. The command
#' line exits 101 when any SNP did not lift. Returns no rows.
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param sequence_dictionary character (Picard SEQUENCE_DICTIONARY)
#' @param chain character (Picard CHAIN)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
lift_over_haplotype_map <- function(input, output, sequence_dictionary, chain) {
  .bm_tool("LiftOverHaplotypeMap", list(INPUT = input, OUTPUT = output, SEQUENCE_DICTIONARY = sequence_dictionary, CHAIN = chain))
}

#' CheckFingerprint: the identity check of INPUT (SAM, BAM or CRAM read groups, or one VCF
#' sample) against the expected sample of GENOTYPES over the blocks of HAPLOTYPE_MAP:
#' FingerprintingSummaryMetrics (one row per read group) and FingerprintingDetailMetrics
#' (one row per block) under the prefix OUTPUT, or SUMMARY_OUTPUT and DETAIL_OUTPUT. The
#' command line exits EXIT_CODE_WHEN_EXPECTED_SAMPLE_NOT_FOUND (no file) or
#' EXIT_CODE_WHEN_NO_VALID_CHECKS (every LOD 0). Python returns one row per file: file and
#' rows.
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param summary_output character (Picard SUMMARY_OUTPUT)
#' @param detail_output character (Picard DETAIL_OUTPUT)
#' @param genotypes character (Picard GENOTYPES)
#' @param haplotype_map character (Picard HAPLOTYPE_MAP)
#' @param expected_sample_alias character (Picard EXPECTED_SAMPLE_ALIAS)
#' @param observed_sample_alias character (Picard OBSERVED_SAMPLE_ALIAS)
#' @param genotype_lod_threshold numeric (Picard GENOTYPE_LOD_THRESHOLD)
#' @param ignore_read_groups logical (Picard IGNORE_READ_GROUPS)
#' @param exit_code_when_expected_sample_not_found integer (Picard EXIT_CODE_WHEN_EXPECTED_SAMPLE_NOT_FOUND)
#' @param exit_code_when_no_valid_checks integer (Picard EXIT_CODE_WHEN_NO_VALID_CHECKS)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
check_fingerprint <- function(input, output = NULL, summary_output = NULL, detail_output = NULL, genotypes, haplotype_map, expected_sample_alias = NULL, observed_sample_alias = NULL, genotype_lod_threshold = NULL, ignore_read_groups = NULL, exit_code_when_expected_sample_not_found = NULL, exit_code_when_no_valid_checks = NULL, validation_stringency = NULL, reference_sequence = NULL) {
  .bm_tool("CheckFingerprint", list(INPUT = input, OUTPUT = output, SUMMARY_OUTPUT = summary_output, DETAIL_OUTPUT = detail_output, GENOTYPES = genotypes, HAPLOTYPE_MAP = haplotype_map, EXPECTED_SAMPLE_ALIAS = expected_sample_alias, OBSERVED_SAMPLE_ALIAS = observed_sample_alias, GENOTYPE_LOD_THRESHOLD = genotype_lod_threshold, IGNORE_READ_GROUPS = ignore_read_groups, EXIT_CODE_WHEN_EXPECTED_SAMPLE_NOT_FOUND = exit_code_when_expected_sample_not_found, EXIT_CODE_WHEN_NO_VALID_CHECKS = exit_code_when_no_valid_checks, VALIDATION_STRINGENCY = validation_stringency, REFERENCE_SEQUENCE = reference_sequence))
}

#' CrosscheckFingerprints: the identity crosscheck of the read groups of SAM, BAM and CRAM
#' files and the samples of VCFs over the blocks of HAPLOTYPE_MAP, grouped by
#' CROSSCHECK_BY: one CrosscheckMetric row per pair of groups (LOD_SCORE and the two
#' tumor-aware LODs, RESULT against LOD_THRESHOLD), with MATRIX_OUTPUT the LODs as a
#' matrix. The command line exits EXIT_CODE_WHEN_NO_VALID_CHECKS (every LOD 0, no file) or
#' EXIT_CODE_WHEN_MISMATCH (after the files).
#' @param input character vector (Picard INPUT)
#' @param input_index_map character (Picard INPUT_INDEX_MAP)
#' @param require_index_files logical (Picard REQUIRE_INDEX_FILES)
#' @param input_sample_map character (Picard INPUT_SAMPLE_MAP)
#' @param input_sample_file_map character (Picard INPUT_SAMPLE_FILE_MAP)
#' @param second_input character vector (Picard SECOND_INPUT)
#' @param second_input_index_map character (Picard SECOND_INPUT_INDEX_MAP)
#' @param second_input_sample_map character (Picard SECOND_INPUT_SAMPLE_MAP)
#' @param sample_individual_map character (Picard SAMPLE_INDIVIDUAL_MAP)
#' @param crosscheck_mode character (Picard CROSSCHECK_MODE)
#' @param output character (Picard OUTPUT)
#' @param matrix_output character (Picard MATRIX_OUTPUT)
#' @param haplotype_map character (Picard HAPLOTYPE_MAP)
#' @param lod_threshold numeric (Picard LOD_THRESHOLD)
#' @param crosscheck_by character (Picard CROSSCHECK_BY)
#' @param num_threads integer (Picard NUM_THREADS)
#' @param calculate_tumor_aware_results logical (Picard CALCULATE_TUMOR_AWARE_RESULTS)
#' @param allow_duplicate_reads logical (Picard ALLOW_DUPLICATE_READS)
#' @param output_errors_only logical (Picard OUTPUT_ERRORS_ONLY)
#' @param loss_of_het_rate numeric (Picard LOSS_OF_HET_RATE)
#' @param expect_all_groups_to_match logical (Picard EXPECT_ALL_GROUPS_TO_MATCH)
#' @param exit_code_when_mismatch integer (Picard EXIT_CODE_WHEN_MISMATCH)
#' @param exit_code_when_no_valid_checks integer (Picard EXIT_CODE_WHEN_NO_VALID_CHECKS)
#' @param max_effect_of_each_haplotype_block numeric (Picard MAX_EFFECT_OF_EACH_HAPLOTYPE_BLOCK)
#' @param test_input_readability logical (Picard TEST_INPUT_READABILITY)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
crosscheck_fingerprints <- function(input, input_index_map = NULL, require_index_files = NULL, input_sample_map = NULL, input_sample_file_map = NULL, second_input = NULL, second_input_index_map = NULL, second_input_sample_map = NULL, sample_individual_map = NULL, crosscheck_mode = NULL, output = NULL, matrix_output = NULL, haplotype_map, lod_threshold = NULL, crosscheck_by = NULL, num_threads = NULL, calculate_tumor_aware_results = NULL, allow_duplicate_reads = NULL, output_errors_only = NULL, loss_of_het_rate = NULL, expect_all_groups_to_match = NULL, exit_code_when_mismatch = NULL, exit_code_when_no_valid_checks = NULL, max_effect_of_each_haplotype_block = NULL, test_input_readability = NULL, validation_stringency = NULL, reference_sequence = NULL) {
  .bm_tool("CrosscheckFingerprints", list(INPUT = input, INPUT_INDEX_MAP = input_index_map, REQUIRE_INDEX_FILES = require_index_files, INPUT_SAMPLE_MAP = input_sample_map, INPUT_SAMPLE_FILE_MAP = input_sample_file_map, SECOND_INPUT = second_input, SECOND_INPUT_INDEX_MAP = second_input_index_map, SECOND_INPUT_SAMPLE_MAP = second_input_sample_map, SAMPLE_INDIVIDUAL_MAP = sample_individual_map, CROSSCHECK_MODE = crosscheck_mode, OUTPUT = output, MATRIX_OUTPUT = matrix_output, HAPLOTYPE_MAP = haplotype_map, LOD_THRESHOLD = lod_threshold, CROSSCHECK_BY = crosscheck_by, NUM_THREADS = num_threads, CALCULATE_TUMOR_AWARE_RESULTS = calculate_tumor_aware_results, ALLOW_DUPLICATE_READS = allow_duplicate_reads, OUTPUT_ERRORS_ONLY = output_errors_only, LOSS_OF_HET_RATE = loss_of_het_rate, EXPECT_ALL_GROUPS_TO_MATCH = expect_all_groups_to_match, EXIT_CODE_WHEN_MISMATCH = exit_code_when_mismatch, EXIT_CODE_WHEN_NO_VALID_CHECKS = exit_code_when_no_valid_checks, MAX_EFFECT_OF_EACH_HAPLOTYPE_BLOCK = max_effect_of_each_haplotype_block, TEST_INPUT_READABILITY = test_input_readability, VALIDATION_STRINGENCY = validation_stringency, REFERENCE_SEQUENCE = reference_sequence))
}

#' CrosscheckReadGroupFingerprints: deprecated subclass of CrosscheckFingerprints, grouped
#' by READGROUP: one CrosscheckMetric row per pair of read groups; with CROSSCHECK_SAMPLES
#' or CROSSCHECK_LIBRARIES the LOD matrix of samples or libraries is the OUTPUT file and
#' no metrics file is written. The command line exits EXIT_CODE_WHEN_NO_VALID_CHECKS
#' (every LOD 0, no file) or EXIT_CODE_WHEN_MISMATCH (after the files).
#' @param input character vector (Picard INPUT)
#' @param crosscheck_samples logical (Picard CROSSCHECK_SAMPLES)
#' @param crosscheck_libraries logical (Picard CROSSCHECK_LIBRARIES)
#' @param expect_all_read_groups_to_match logical (Picard EXPECT_ALL_READ_GROUPS_TO_MATCH)
#' @param input_index_map character (Picard INPUT_INDEX_MAP)
#' @param require_index_files logical (Picard REQUIRE_INDEX_FILES)
#' @param input_sample_map character (Picard INPUT_SAMPLE_MAP)
#' @param input_sample_file_map character (Picard INPUT_SAMPLE_FILE_MAP)
#' @param second_input character vector (Picard SECOND_INPUT)
#' @param second_input_index_map character (Picard SECOND_INPUT_INDEX_MAP)
#' @param second_input_sample_map character (Picard SECOND_INPUT_SAMPLE_MAP)
#' @param sample_individual_map character (Picard SAMPLE_INDIVIDUAL_MAP)
#' @param crosscheck_mode character (Picard CROSSCHECK_MODE)
#' @param output character (Picard OUTPUT)
#' @param matrix_output character (Picard MATRIX_OUTPUT)
#' @param haplotype_map character (Picard HAPLOTYPE_MAP)
#' @param lod_threshold numeric (Picard LOD_THRESHOLD)
#' @param crosscheck_by character (Picard CROSSCHECK_BY)
#' @param num_threads integer (Picard NUM_THREADS)
#' @param calculate_tumor_aware_results logical (Picard CALCULATE_TUMOR_AWARE_RESULTS)
#' @param allow_duplicate_reads logical (Picard ALLOW_DUPLICATE_READS)
#' @param output_errors_only logical (Picard OUTPUT_ERRORS_ONLY)
#' @param loss_of_het_rate numeric (Picard LOSS_OF_HET_RATE)
#' @param expect_all_groups_to_match logical (Picard EXPECT_ALL_GROUPS_TO_MATCH)
#' @param exit_code_when_mismatch integer (Picard EXIT_CODE_WHEN_MISMATCH)
#' @param exit_code_when_no_valid_checks integer (Picard EXIT_CODE_WHEN_NO_VALID_CHECKS)
#' @param max_effect_of_each_haplotype_block numeric (Picard MAX_EFFECT_OF_EACH_HAPLOTYPE_BLOCK)
#' @param test_input_readability logical (Picard TEST_INPUT_READABILITY)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
crosscheck_read_group_fingerprints <- function(input, crosscheck_samples = NULL, crosscheck_libraries = NULL, expect_all_read_groups_to_match = NULL, input_index_map = NULL, require_index_files = NULL, input_sample_map = NULL, input_sample_file_map = NULL, second_input = NULL, second_input_index_map = NULL, second_input_sample_map = NULL, sample_individual_map = NULL, crosscheck_mode = NULL, output = NULL, matrix_output = NULL, haplotype_map, lod_threshold = NULL, crosscheck_by = NULL, num_threads = NULL, calculate_tumor_aware_results = NULL, allow_duplicate_reads = NULL, output_errors_only = NULL, loss_of_het_rate = NULL, expect_all_groups_to_match = NULL, exit_code_when_mismatch = NULL, exit_code_when_no_valid_checks = NULL, max_effect_of_each_haplotype_block = NULL, test_input_readability = NULL, validation_stringency = NULL, reference_sequence = NULL) {
  .bm_tool("CrosscheckReadGroupFingerprints", list(INPUT = input, CROSSCHECK_SAMPLES = crosscheck_samples, CROSSCHECK_LIBRARIES = crosscheck_libraries, EXPECT_ALL_READ_GROUPS_TO_MATCH = expect_all_read_groups_to_match, INPUT_INDEX_MAP = input_index_map, REQUIRE_INDEX_FILES = require_index_files, INPUT_SAMPLE_MAP = input_sample_map, INPUT_SAMPLE_FILE_MAP = input_sample_file_map, SECOND_INPUT = second_input, SECOND_INPUT_INDEX_MAP = second_input_index_map, SECOND_INPUT_SAMPLE_MAP = second_input_sample_map, SAMPLE_INDIVIDUAL_MAP = sample_individual_map, CROSSCHECK_MODE = crosscheck_mode, OUTPUT = output, MATRIX_OUTPUT = matrix_output, HAPLOTYPE_MAP = haplotype_map, LOD_THRESHOLD = lod_threshold, CROSSCHECK_BY = crosscheck_by, NUM_THREADS = num_threads, CALCULATE_TUMOR_AWARE_RESULTS = calculate_tumor_aware_results, ALLOW_DUPLICATE_READS = allow_duplicate_reads, OUTPUT_ERRORS_ONLY = output_errors_only, LOSS_OF_HET_RATE = loss_of_het_rate, EXPECT_ALL_GROUPS_TO_MATCH = expect_all_groups_to_match, EXIT_CODE_WHEN_MISMATCH = exit_code_when_mismatch, EXIT_CODE_WHEN_NO_VALID_CHECKS = exit_code_when_no_valid_checks, MAX_EFFECT_OF_EACH_HAPLOTYPE_BLOCK = max_effect_of_each_haplotype_block, TEST_INPUT_READABILITY = test_input_readability, VALIDATION_STRINGENCY = validation_stringency, REFERENCE_SEQUENCE = reference_sequence))
}

#' ClusterCrosscheckMetrics: the rows of a CrosscheckFingerprints metrics file whose two
#' groups fall in one cluster, the clusters the connected groups of the pairs with
#' LOD_SCORE above LOD_THRESHOLD: one ClusteredCrosscheckMetric row per such input row,
#' with CLUSTER (the cluster's id) and CLUSTER_SIZE (its groups).
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param lod_threshold numeric (Picard LOD_THRESHOLD)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
cluster_crosscheck_metrics <- function(input, output = NULL, lod_threshold = NULL) {
  .bm_tool("ClusterCrosscheckMetrics", list(INPUT = input, OUTPUT = output, LOD_THRESHOLD = lod_threshold))
}

#' ExtractFingerprint: writes OUTPUT: the fingerprint of the one sample of INPUT over the
#' blocks of HAPLOTYPE_MAP as a VCF, one record per block (every SNP with
#' EXTRACT_NON_REPRESENTATIVES_TOO) with AD, DP and PL, the genotype likelihoods of the
#' contaminated person (of the contaminant with EXTRACT_CONTAMINATION) at the
#' contamination CONTAMINATION, with an index beside it. Returns no rows.
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param haplotype_map character (Picard HAPLOTYPE_MAP)
#' @param contamination numeric (Picard CONTAMINATION)
#' @param sample_alias character (Picard SAMPLE_ALIAS)
#' @param locus_max_reads integer (Picard LOCUS_MAX_READS)
#' @param extract_contamination logical (Picard EXTRACT_CONTAMINATION)
#' @param test_input_readability logical (Picard TEST_INPUT_READABILITY)
#' @param extract_non_representatives_too logical (Picard EXTRACT_NON_REPRESENTATIVES_TOO)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
extract_fingerprint <- function(input, output, haplotype_map, contamination = NULL, sample_alias = NULL, locus_max_reads = NULL, extract_contamination = NULL, test_input_readability = NULL, extract_non_representatives_too = NULL, reference_sequence, validation_stringency = NULL) {
  .bm_tool("ExtractFingerprint", list(INPUT = input, OUTPUT = output, HAPLOTYPE_MAP = haplotype_map, CONTAMINATION = contamination, SAMPLE_ALIAS = sample_alias, LOCUS_MAX_READS = locus_max_reads, EXTRACT_CONTAMINATION = extract_contamination, TEST_INPUT_READABILITY = test_input_readability, EXTRACT_NON_REPRESENTATIVES_TOO = extract_non_representatives_too, REFERENCE_SEQUENCE = reference_sequence, VALIDATION_STRINGENCY = validation_stringency))
}

#' IdentifyContaminant: writes OUTPUT: the fingerprint of the contaminant in INPUT (of the
#' contaminated person with EXTRACT_CONTAMINATED) at the contamination CONTAMINATION over
#' the blocks of HAPLOTYPE_MAP as a VCF, one record per block with AD, DP and PL, with an
#' index beside it. Returns no rows.
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param haplotype_map character (Picard HAPLOTYPE_MAP)
#' @param contamination numeric (Picard CONTAMINATION)
#' @param sample_alias character (Picard SAMPLE_ALIAS)
#' @param locus_max_reads integer (Picard LOCUS_MAX_READS)
#' @param extract_contaminated logical (Picard EXTRACT_CONTAMINATED)
#' @param test_input_readability logical (Picard TEST_INPUT_READABILITY)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
identify_contaminant <- function(input, output, haplotype_map, contamination = NULL, sample_alias = NULL, locus_max_reads = NULL, extract_contaminated = NULL, test_input_readability = NULL, reference_sequence, validation_stringency = NULL) {
  .bm_tool("IdentifyContaminant", list(INPUT = input, OUTPUT = output, HAPLOTYPE_MAP = haplotype_map, CONTAMINATION = contamination, SAMPLE_ALIAS = sample_alias, LOCUS_MAX_READS = locus_max_reads, EXTRACT_CONTAMINATED = extract_contaminated, TEST_INPUT_READABILITY = test_input_readability, REFERENCE_SEQUENCE = reference_sequence, VALIDATION_STRINGENCY = validation_stringency))
}

#' CalculateFingerprintMetrics: one FingerprintMetrics row per fingerprint of the SAM, BAM
#' and VCF inputs (a CRAM is refused) over the blocks of HAPLOTYPE_MAP, grouped by
#' CALCULATE_BY: the genotype counts against the map's expectation as chi-squared p-values
#' and cross entropies, the LOD of the fingerprint against itself and its
#' DISCRIMINATORY_POWER against 100 permutations of itself.
#' @param input character vector (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param haplotype_map character (Picard HAPLOTYPE_MAP)
#' @param calculate_by character (Picard CALCULATE_BY)
#' @param genotype_lod_threshold numeric (Picard GENOTYPE_LOD_THRESHOLD)
#' @param number_of_sampling integer (Picard NUMBER_OF_SAMPLING)
#' @param test_input_readability logical (Picard TEST_INPUT_READABILITY)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
calculate_fingerprint_metrics <- function(input, output = NULL, haplotype_map, calculate_by = NULL, genotype_lod_threshold = NULL, number_of_sampling = NULL, test_input_readability = NULL, validation_stringency = NULL, reference_sequence = NULL) {
  .bm_tool("CalculateFingerprintMetrics", list(INPUT = input, OUTPUT = output, HAPLOTYPE_MAP = haplotype_map, CALCULATE_BY = calculate_by, GENOTYPE_LOD_THRESHOLD = genotype_lod_threshold, NUMBER_OF_SAMPLING = number_of_sampling, TEST_INPUT_READABILITY = test_input_readability, VALIDATION_STRINGENCY = validation_stringency, REFERENCE_SEQUENCE = reference_sequence))
}

#' ValidateSamFile: the header, record, flag, CIGAR, mate, sort-order, tag and quality
#' errors of a BAM, CRAM or SAM text as Picard's ValidateSamFile reports them: one line
#' per error (MODE=VERBOSE) or a count per type (MODE=SUMMARY), exit 0 clean, 1 warnings,
#' 2 errors and warnings, 3 errors.
#' @param input character (Picard INPUT)
#' @param mode character (Picard MODE)
#' @param max_output integer (Picard MAX_OUTPUT)
#' @param ignore character vector (Picard IGNORE)
#' @param ignore_warnings logical (Picard IGNORE_WARNINGS)
#' @param skip_mate_validation logical (Picard SKIP_MATE_VALIDATION)
#' @param tmp_dir character vector (Picard TMP_DIR)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param is_bisulfite_sequenced logical (Picard IS_BISULFITE_SEQUENCED)
#' @param validate_index logical (Picard VALIDATE_INDEX)
#' @param index_validation_stringency character (Picard INDEX_VALIDATION_STRINGENCY)
#' @param output character (Picard OUTPUT)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
validate_sam_file <- function(input, mode = NULL, max_output = NULL, ignore = NULL, ignore_warnings = NULL, skip_mate_validation = NULL, tmp_dir = NULL, reference_sequence = NULL, is_bisulfite_sequenced = NULL, validate_index = NULL, index_validation_stringency = NULL, output = NULL) {
  .bm_tool("ValidateSamFile", list(INPUT = input, MODE = mode, MAX_OUTPUT = max_output, IGNORE = ignore, IGNORE_WARNINGS = ignore_warnings, SKIP_MATE_VALIDATION = skip_mate_validation, TMP_DIR = tmp_dir, REFERENCE_SEQUENCE = reference_sequence, IS_BISULFITE_SEQUENCED = is_bisulfite_sequenced, VALIDATE_INDEX = validate_index, INDEX_VALIDATION_STRINGENCY = index_validation_stringency, OUTPUT = output))
}

#' CollectSamErrorMetrics: error rates of the bases of a coordinate-sorted BAM against the
#' reference, one file per ERROR_METRICS directive at OUTPUT.<error>_by_<stratifiers> plus
#' FILE_EXTENSION (the 26 defaults without ERROR_METRICS); Python returns one row per
#' file, its path and its rows.
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param error_metrics character vector (Picard ERROR_METRICS)
#' @param error_value character (Picard ERROR_VALUE)
#' @param stratifier_value character (Picard STRATIFIER_VALUE)
#' @param vcf character (Picard VCF)
#' @param intervals character vector (Picard INTERVALS)
#' @param min_mapping_q integer (Picard MIN_MAPPING_Q)
#' @param min_base_q integer (Picard MIN_BASE_Q)
#' @param prior_q integer (Picard PRIOR_Q)
#' @param max_loci integer (Picard MAX_LOCI)
#' @param long_homopolymer integer (Picard LONG_HOMOPOLYMER)
#' @param location_bin_size integer (Picard LOCATION_BIN_SIZE)
#' @param probability numeric (Picard PROBABILITY)
#' @param progress_step_interval integer (Picard PROGRESS_STEP_INTERVAL)
#' @param interval_iterator logical (Picard INTERVAL_ITERATOR)
#' @param file_extension character (Picard FILE_EXTENSION)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_sam_error_metrics <- function(input, output, reference_sequence, error_metrics = NULL, error_value = NULL, stratifier_value = NULL, vcf = NULL, intervals = NULL, min_mapping_q = NULL, min_base_q = NULL, prior_q = NULL, max_loci = NULL, long_homopolymer = NULL, location_bin_size = NULL, probability = NULL, progress_step_interval = NULL, interval_iterator = NULL, file_extension = NULL, validation_stringency = NULL) {
  .bm_tool("CollectSamErrorMetrics", list(INPUT = input, OUTPUT = output, REFERENCE_SEQUENCE = reference_sequence, ERROR_METRICS = error_metrics, ERROR_VALUE = error_value, STRATIFIER_VALUE = stratifier_value, VCF = vcf, INTERVALS = intervals, MIN_MAPPING_Q = min_mapping_q, MIN_BASE_Q = min_base_q, PRIOR_Q = prior_q, MAX_LOCI = max_loci, LONG_HOMOPOLYMER = long_homopolymer, LOCATION_BIN_SIZE = location_bin_size, PROBABILITY = probability, PROGRESS_STEP_INTERVAL = progress_step_interval, INTERVAL_ITERATOR = interval_iterator, FILE_EXTENSION = file_extension, VALIDATION_STRINGENCY = validation_stringency))
}

#' BaitDesigner: designs baits for hybrid selection over the targets of an interval list
#' against the reference and writes DESIGN_NAME.targets.interval_list,
#' .baits.interval_list, .design_parameters.txt, .design.fasta and the pool files into
#' OUTPUT_DIRECTORY (default DESIGN_NAME). Returns one row: TARGET_TERRITORY,
#' TARGET_COUNT, BAIT_TERRITORY, BAIT_COUNT, BAIT_TARGET_TERRITORY_INTERSECTION,
#' ZERO_BAIT_TARGETS and DESIGN_EFFICIENCY.
#' @param targets character (Picard TARGETS)
#' @param design_name character (Picard DESIGN_NAME)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param output_directory character (Picard OUTPUT_DIRECTORY)
#' @param left_primer character (Picard LEFT_PRIMER)
#' @param right_primer character (Picard RIGHT_PRIMER)
#' @param design_strategy character (Picard DESIGN_STRATEGY)
#' @param bait_size integer (Picard BAIT_SIZE)
#' @param minimum_baits_per_target integer (Picard MINIMUM_BAITS_PER_TARGET)
#' @param bait_offset integer (Picard BAIT_OFFSET)
#' @param padding integer (Picard PADDING)
#' @param repeat_tolerance integer (Picard REPEAT_TOLERANCE)
#' @param pool_size integer (Picard POOL_SIZE)
#' @param fill_pools logical (Picard FILL_POOLS)
#' @param design_on_target_strand logical (Picard DESIGN_ON_TARGET_STRAND)
#' @param merge_nearby_targets logical (Picard MERGE_NEARBY_TARGETS)
#' @param output_agilent_files logical (Picard OUTPUT_AGILENT_FILES)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
bait_designer <- function(targets, design_name, reference_sequence, output_directory = NULL, left_primer = NULL, right_primer = NULL, design_strategy = NULL, bait_size = NULL, minimum_baits_per_target = NULL, bait_offset = NULL, padding = NULL, repeat_tolerance = NULL, pool_size = NULL, fill_pools = NULL, design_on_target_strand = NULL, merge_nearby_targets = NULL, output_agilent_files = NULL) {
  .bm_tool("BaitDesigner", list(TARGETS = targets, DESIGN_NAME = design_name, REFERENCE_SEQUENCE = reference_sequence, OUTPUT_DIRECTORY = output_directory, LEFT_PRIMER = left_primer, RIGHT_PRIMER = right_primer, DESIGN_STRATEGY = design_strategy, BAIT_SIZE = bait_size, MINIMUM_BAITS_PER_TARGET = minimum_baits_per_target, BAIT_OFFSET = bait_offset, PADDING = padding, REPEAT_TOLERANCE = repeat_tolerance, POOL_SIZE = pool_size, FILL_POOLS = fill_pools, DESIGN_ON_TARGET_STRAND = design_on_target_strand, MERGE_NEARBY_TARGETS = merge_nearby_targets, OUTPUT_AGILENT_FILES = output_agilent_files))
}

#' CollectQualityYieldMetricsFlow: one row of read and flow totals of a flow-based
#' (Ultima, LS454) BAM: PF flows, flows at flow quality 20 and 30, and the yield;
#' INCLUDE_BQ_HISTOGRAM adds the flow quality histogram and the per-cycle quality
#' statistics. Best effort (tier D).
#' @param input character (Picard INPUT)
#' @param include_bq_histogram logical (Picard INCLUDE_BQ_HISTOGRAM)
#' @param include_secondary_alignments logical (Picard INCLUDE_SECONDARY_ALIGNMENTS)
#' @param include_supplemental_alignments logical (Picard INCLUDE_SUPPLEMENTAL_ALIGNMENTS)
#' @param flow_ignore_t0_tag logical (Picard FLOW_IGNORE_T0_TAG)
#' @param flow_fill_empty_bins_value numeric (Picard FLOW_FILL_EMPTY_BINS_VALUE)
#' @param stop_after integer (Picard STOP_AFTER)
#' @param output character (Picard OUTPUT)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @param assume_sorted logical (Picard ASSUME_SORTED)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_quality_yield_metrics_flow <- function(input, include_bq_histogram = NULL, include_secondary_alignments = NULL, include_supplemental_alignments = NULL, flow_ignore_t0_tag = NULL, flow_fill_empty_bins_value = NULL, stop_after = NULL, output = NULL, validation_stringency = NULL, assume_sorted = NULL, reference_sequence = NULL) {
  .bm_tool("CollectQualityYieldMetricsFlow", list(INPUT = input, INCLUDE_BQ_HISTOGRAM = include_bq_histogram, INCLUDE_SECONDARY_ALIGNMENTS = include_secondary_alignments, INCLUDE_SUPPLEMENTAL_ALIGNMENTS = include_supplemental_alignments, FLOW_IGNORE_T0_TAG = flow_ignore_t0_tag, FLOW_FILL_EMPTY_BINS_VALUE = flow_fill_empty_bins_value, STOP_AFTER = stop_after, OUTPUT = output, VALIDATION_STRINGENCY = validation_stringency, ASSUME_SORTED = assume_sorted, REFERENCE_SEQUENCE = reference_sequence))
}

#' CollectIlluminaLaneMetrics: reads the InterOp tile metrics of an Illumina run folder
#' and writes OUTPUT_PREFIX.illumina_lane_metrics (one row per lane: CLUSTER_DENSITY,
#' LANE) and OUTPUT_PREFIX.illumina_phasing_metrics (per lane and template read: LANE,
#' TYPE_NAME, PHASING_APPLIED, PREPHASING_APPLIED) into OUTPUT_DIRECTORY; returns each
#' file with its rows.
#' @param run_directory character (Picard RUN_DIRECTORY)
#' @param output_directory character (Picard OUTPUT_DIRECTORY)
#' @param output_prefix character (Picard OUTPUT_PREFIX)
#' @param read_structure character (Picard READ_STRUCTURE)
#' @param file_extension character (Picard FILE_EXTENSION)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_illumina_lane_metrics <- function(run_directory, output_directory, output_prefix, read_structure = NULL, file_extension = NULL, validation_stringency = NULL) {
  .bm_tool("CollectIlluminaLaneMetrics", list(RUN_DIRECTORY = run_directory, OUTPUT_DIRECTORY = output_directory, OUTPUT_PREFIX = output_prefix, READ_STRUCTURE = read_structure, FILE_EXTENSION = file_extension, VALIDATION_STRINGENCY = validation_stringency))
}

#' CheckIlluminaDirectory: checks that the files of an Illumina BaseCalls directory are
#' present and non-empty for each of LANES, as Picard's CheckIlluminaDirectory does: the
#' log lines on standard error, ./errors.count and exit 1 on a failed check; returns one
#' row per lane (LANE, ERRORS).
#' @param basecalls_dir character (Picard BASECALLS_DIR)
#' @param read_structure character (Picard READ_STRUCTURE)
#' @param lanes integer vector (Picard LANES)
#' @param tile_numbers integer vector (Picard TILE_NUMBERS)
#' @param data_types character vector (Picard DATA_TYPES)
#' @param fake_files logical (Picard FAKE_FILES)
#' @param link_locs logical (Picard LINK_LOCS)
#' @param verbosity character (Picard VERBOSITY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
check_illumina_directory <- function(basecalls_dir, read_structure, lanes, tile_numbers = NULL, data_types = NULL, fake_files = NULL, link_locs = NULL, verbosity = NULL) {
  .bm_tool("CheckIlluminaDirectory", list(BASECALLS_DIR = basecalls_dir, READ_STRUCTURE = read_structure, LANES = lanes, TILE_NUMBERS = tile_numbers, DATA_TYPES = data_types, FAKE_FILES = fake_files, LINK_LOCS = link_locs, VERBOSITY = verbosity))
}

#' CollectHiSeqXPfFailMetrics: classifies the clusters of one lane of an Illumina
#' BaseCalls directory that failed the filter (read 0 of 24T: EMPTY, POLYCLONAL,
#' MISALIGNED, UNKNOWN) and writes OUTPUT.pffail_summary_metrics (the All row, then one
#' row per tile) and, with PROB_EXPLICIT_READS above 0, OUTPUT.pffail_detailed_metrics
#' (one row per sampled cluster); returns each file with its rows. A tile that fails while
#' it is read gives exit 4 and no file.
#' @param basecalls_dir character (Picard BASECALLS_DIR)
#' @param lane integer (Picard LANE)
#' @param output character (Picard OUTPUT)
#' @param prob_explicit_reads numeric (Picard PROB_EXPLICIT_READS)
#' @param num_processors integer (Picard NUM_PROCESSORS)
#' @param n_cycles integer (Picard N_CYCLES)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_hi_seq_x_pf_fail_metrics <- function(basecalls_dir, lane, output, prob_explicit_reads = NULL, num_processors = NULL, n_cycles = NULL, validation_stringency = NULL) {
  .bm_tool("CollectHiSeqXPfFailMetrics", list(BASECALLS_DIR = basecalls_dir, LANE = lane, OUTPUT = output, PROB_EXPLICIT_READS = prob_explicit_reads, NUM_PROCESSORS = num_processors, N_CYCLES = n_cycles, VALIDATION_STRINGENCY = validation_stringency))
}

#' ExtractIlluminaBarcodes: matches the barcode reads of every cluster of the given lanes
#' of an Illumina BaseCalls directory against BARCODE or BARCODE_FILE, writes one
#' s_<lane>_<tile>_barcode.txt per tile into OUTPUT_DIR and METRICS_FILE (one
#' BarcodeMetric row per barcode, then the no-match row); returns the rows. A tile that
#' fails while it is read gives exit 4 and no file.
#' @param basecalls_dir character (Picard BASECALLS_DIR)
#' @param lane integer vector (Picard LANE)
#' @param read_structure character (Picard READ_STRUCTURE)
#' @param barcode_file character (Picard BARCODE_FILE)
#' @param barcode character vector (Picard BARCODE)
#' @param output character (Picard METRICS_FILE)
#' @param output_dir character (Picard OUTPUT_DIR)
#' @param max_mismatches integer (Picard MAX_MISMATCHES)
#' @param min_mismatch_delta integer (Picard MIN_MISMATCH_DELTA)
#' @param max_no_calls integer (Picard MAX_NO_CALLS)
#' @param minimum_base_quality integer (Picard MINIMUM_BASE_QUALITY)
#' @param compress_outputs logical (Picard COMPRESS_OUTPUTS)
#' @param num_processors integer (Picard NUM_PROCESSORS)
#' @param distance_mode character (Picard DISTANCE_MODE)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
extract_illumina_barcodes <- function(basecalls_dir, lane, read_structure, barcode_file = NULL, barcode = NULL, output = NULL, output_dir = NULL, max_mismatches = NULL, min_mismatch_delta = NULL, max_no_calls = NULL, minimum_base_quality = NULL, compress_outputs = NULL, num_processors = NULL, distance_mode = NULL, validation_stringency = NULL) {
  .bm_tool("ExtractIlluminaBarcodes", list(BASECALLS_DIR = basecalls_dir, LANE = lane, READ_STRUCTURE = read_structure, BARCODE_FILE = barcode_file, BARCODE = barcode, METRICS_FILE = output, OUTPUT_DIR = output_dir, MAX_MISMATCHES = max_mismatches, MIN_MISMATCH_DELTA = min_mismatch_delta, MAX_NO_CALLS = max_no_calls, MINIMUM_BASE_QUALITY = minimum_base_quality, COMPRESS_OUTPUTS = compress_outputs, NUM_PROCESSORS = num_processors, DISTANCE_MODE = distance_mode, VALIDATION_STRINGENCY = validation_stringency))
}

#' CollectIlluminaBasecallingMetrics: counts the clusters and PF clusters of one lane of
#' an Illumina BaseCalls directory per barcode of the s_<lane>_<tile>_barcode.txt files
#' (with INPUT, the barcode list) and for the lane, with their per-tile means and SDs;
#' writes OUTPUT (one IlluminaBasecallingMetrics row per barcode, then the lane row) and
#' returns the rows.
#' @param basecalls_dir character (Picard BASECALLS_DIR)
#' @param lane integer (Picard LANE)
#' @param read_structure character (Picard READ_STRUCTURE)
#' @param barcodes_dir character (Picard BARCODES_DIR)
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_illumina_basecalling_metrics <- function(basecalls_dir, lane, read_structure, barcodes_dir = NULL, input = NULL, output = NULL, validation_stringency = NULL) {
  .bm_tool("CollectIlluminaBasecallingMetrics", list(BASECALLS_DIR = basecalls_dir, LANE = lane, READ_STRUCTURE = read_structure, BARCODES_DIR = barcodes_dir, INPUT = input, OUTPUT = output, VALIDATION_STRINGENCY = validation_stringency))
}

#' IlluminaBasecallsToFastq: no rows; reads an Illumina BaseCalls directory for one or
#' more lanes and writes FASTQ files per template ({prefix}.{n}.fastq[.gz]), sample
#' barcode ({prefix}.barcode_{n}.fastq[.gz]) and molecular index
#' ({prefix}.index_{n}.fastq[.gz]) read, either for OUTPUT_PREFIX or demultiplexed by
#' MULTIPLEX_PARAMS.
#' @param basecalls_dir character (Picard BASECALLS_DIR)
#' @param lane integer vector (Picard LANE)
#' @param read_structure character (Picard READ_STRUCTURE)
#' @param run_barcode character (Picard RUN_BARCODE)
#' @param barcodes_dir character (Picard BARCODES_DIR)
#' @param output_prefix character (Picard OUTPUT_PREFIX)
#' @param multiplex_params character (Picard MULTIPLEX_PARAMS)
#' @param machine_name character (Picard MACHINE_NAME)
#' @param flowcell_barcode character (Picard FLOWCELL_BARCODE)
#' @param read_name_format character (Picard READ_NAME_FORMAT)
#' @param compress_outputs logical (Picard COMPRESS_OUTPUTS)
#' @param adapters_to_check character vector (Picard ADAPTERS_TO_CHECK)
#' @param five_prime_adapter character (Picard FIVE_PRIME_ADAPTER)
#' @param three_prime_adapter character (Picard THREE_PRIME_ADAPTER)
#' @param trimming_quality integer (Picard TRIMMING_QUALITY)
#' @param min_trimmed_length integer (Picard MIN_TRIMMED_LENGTH)
#' @param num_processors integer (Picard NUM_PROCESSORS)
#' @param first_tile integer (Picard FIRST_TILE)
#' @param tile_limit integer (Picard TILE_LIMIT)
#' @param apply_eamss_filter logical (Picard APPLY_EAMSS_FILTER)
#' @param sort logical (Picard SORT)
#' @param max_reads_in_ram_per_tile integer (Picard MAX_READS_IN_RAM_PER_TILE)
#' @param max_records_in_ram integer (Picard MAX_RECORDS_IN_RAM)
#' @param include_non_pf_reads logical (Picard INCLUDE_NON_PF_READS)
#' @param ignore_unexpected_barcodes logical (Picard IGNORE_UNEXPECTED_BARCODES)
#' @param match_barcodes_inline logical (Picard MATCH_BARCODES_INLINE)
#' @param metrics_file character (Picard METRICS_FILE)
#' @param input_params_file character (Picard INPUT_PARAMS_FILE)
#' @param distance_mode character (Picard DISTANCE_MODE)
#' @param max_mismatches integer (Picard MAX_MISMATCHES)
#' @param min_mismatch_delta integer (Picard MIN_MISMATCH_DELTA)
#' @param max_no_calls integer (Picard MAX_NO_CALLS)
#' @param minimum_base_quality integer (Picard MINIMUM_BASE_QUALITY)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param create_md5_file logical (Picard CREATE_MD5_FILE)
#' @param tmp_dir character vector (Picard TMP_DIR)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
illumina_basecalls_to_fastq <- function(basecalls_dir, lane, read_structure, run_barcode, barcodes_dir = NULL, output_prefix = NULL, multiplex_params = NULL, machine_name = NULL, flowcell_barcode = NULL, read_name_format = NULL, compress_outputs = NULL, adapters_to_check = NULL, five_prime_adapter = NULL, three_prime_adapter = NULL, trimming_quality = NULL, min_trimmed_length = NULL, num_processors = NULL, first_tile = NULL, tile_limit = NULL, apply_eamss_filter = NULL, sort = NULL, max_reads_in_ram_per_tile = NULL, max_records_in_ram = NULL, include_non_pf_reads = NULL, ignore_unexpected_barcodes = NULL, match_barcodes_inline = NULL, metrics_file = NULL, input_params_file = NULL, distance_mode = NULL, max_mismatches = NULL, min_mismatch_delta = NULL, max_no_calls = NULL, minimum_base_quality = NULL, compression_level = NULL, create_md5_file = NULL, tmp_dir = NULL, validation_stringency = NULL) {
  .bm_tool("IlluminaBasecallsToFastq", list(BASECALLS_DIR = basecalls_dir, LANE = lane, READ_STRUCTURE = read_structure, RUN_BARCODE = run_barcode, BARCODES_DIR = barcodes_dir, OUTPUT_PREFIX = output_prefix, MULTIPLEX_PARAMS = multiplex_params, MACHINE_NAME = machine_name, FLOWCELL_BARCODE = flowcell_barcode, READ_NAME_FORMAT = read_name_format, COMPRESS_OUTPUTS = compress_outputs, ADAPTERS_TO_CHECK = adapters_to_check, FIVE_PRIME_ADAPTER = five_prime_adapter, THREE_PRIME_ADAPTER = three_prime_adapter, TRIMMING_QUALITY = trimming_quality, MIN_TRIMMED_LENGTH = min_trimmed_length, NUM_PROCESSORS = num_processors, FIRST_TILE = first_tile, TILE_LIMIT = tile_limit, APPLY_EAMSS_FILTER = apply_eamss_filter, SORT = sort, MAX_READS_IN_RAM_PER_TILE = max_reads_in_ram_per_tile, MAX_RECORDS_IN_RAM = max_records_in_ram, INCLUDE_NON_PF_READS = include_non_pf_reads, IGNORE_UNEXPECTED_BARCODES = ignore_unexpected_barcodes, MATCH_BARCODES_INLINE = match_barcodes_inline, METRICS_FILE = metrics_file, INPUT_PARAMS_FILE = input_params_file, DISTANCE_MODE = distance_mode, MAX_MISMATCHES = max_mismatches, MIN_MISMATCH_DELTA = min_mismatch_delta, MAX_NO_CALLS = max_no_calls, MINIMUM_BASE_QUALITY = minimum_base_quality, COMPRESSION_LEVEL = compression_level, CREATE_MD5_FILE = create_md5_file, TMP_DIR = tmp_dir, VALIDATION_STRINGENCY = validation_stringency))
}

#' IlluminaBasecallsToSam: no rows; reads an Illumina BaseCalls directory for one or more
#' lanes and writes unaligned SAM, BAM or CRAM files for OUTPUT or demultiplexed by
#' LIBRARY_PARAMS / BARCODE_PARAMS, with @RG headers, XN/BC/QT/RX/QX tags and XT adapter
#' marks.
#' @param basecalls_dir character (Picard BASECALLS_DIR)
#' @param lane integer vector (Picard LANE)
#' @param read_structure character (Picard READ_STRUCTURE)
#' @param run_barcode character (Picard RUN_BARCODE)
#' @param barcodes_dir character (Picard BARCODES_DIR)
#' @param output character (Picard OUTPUT)
#' @param sample_alias character (Picard SAMPLE_ALIAS)
#' @param read_group_id character (Picard READ_GROUP_ID)
#' @param library_name character (Picard LIBRARY_NAME)
#' @param sequencing_center character (Picard SEQUENCING_CENTER)
#' @param run_start_date character (Picard RUN_START_DATE)
#' @param platform character (Picard PLATFORM)
#' @param include_bc_in_rg_tag logical (Picard INCLUDE_BC_IN_RG_TAG)
#' @param barcode_params character (Picard BARCODE_PARAMS)
#' @param library_params character (Picard LIBRARY_PARAMS)
#' @param adapters_to_check character vector (Picard ADAPTERS_TO_CHECK)
#' @param five_prime_adapter character (Picard FIVE_PRIME_ADAPTER)
#' @param three_prime_adapter character (Picard THREE_PRIME_ADAPTER)
#' @param num_processors integer (Picard NUM_PROCESSORS)
#' @param first_tile integer (Picard FIRST_TILE)
#' @param tile_limit integer (Picard TILE_LIMIT)
#' @param process_single_tile integer (Picard PROCESS_SINGLE_TILE)
#' @param apply_eamss_filter logical (Picard APPLY_EAMSS_FILTER)
#' @param max_reads_in_ram_per_tile integer (Picard MAX_READS_IN_RAM_PER_TILE)
#' @param max_records_in_ram integer (Picard MAX_RECORDS_IN_RAM)
#' @param include_non_pf_reads logical (Picard INCLUDE_NON_PF_READS)
#' @param ignore_unexpected_barcodes logical (Picard IGNORE_UNEXPECTED_BARCODES)
#' @param molecular_index_tag character (Picard MOLECULAR_INDEX_TAG)
#' @param molecular_index_base_quality_tag character (Picard MOLECULAR_INDEX_BASE_QUALITY_TAG)
#' @param tag_per_molecular_index character vector (Picard TAG_PER_MOLECULAR_INDEX)
#' @param barcode_population_strategy character (Picard BARCODE_POPULATION_STRATEGY)
#' @param include_barcode_quality logical (Picard INCLUDE_BARCODE_QUALITY)
#' @param sort logical (Picard SORT)
#' @param match_barcodes_inline logical (Picard MATCH_BARCODES_INLINE)
#' @param metrics_file character (Picard METRICS_FILE)
#' @param input_params_file character (Picard INPUT_PARAMS_FILE)
#' @param distance_mode character (Picard DISTANCE_MODE)
#' @param max_mismatches integer (Picard MAX_MISMATCHES)
#' @param min_mismatch_delta integer (Picard MIN_MISMATCH_DELTA)
#' @param max_no_calls integer (Picard MAX_NO_CALLS)
#' @param minimum_base_quality integer (Picard MINIMUM_BASE_QUALITY)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param create_md5_file logical (Picard CREATE_MD5_FILE)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param tmp_dir character vector (Picard TMP_DIR)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
illumina_basecalls_to_sam <- function(basecalls_dir, lane, read_structure, run_barcode, barcodes_dir = NULL, output = NULL, sample_alias = NULL, read_group_id = NULL, library_name = NULL, sequencing_center = NULL, run_start_date = NULL, platform = NULL, include_bc_in_rg_tag = NULL, barcode_params = NULL, library_params = NULL, adapters_to_check = NULL, five_prime_adapter = NULL, three_prime_adapter = NULL, num_processors = NULL, first_tile = NULL, tile_limit = NULL, process_single_tile = NULL, apply_eamss_filter = NULL, max_reads_in_ram_per_tile = NULL, max_records_in_ram = NULL, include_non_pf_reads = NULL, ignore_unexpected_barcodes = NULL, molecular_index_tag = NULL, molecular_index_base_quality_tag = NULL, tag_per_molecular_index = NULL, barcode_population_strategy = NULL, include_barcode_quality = NULL, sort = NULL, match_barcodes_inline = NULL, metrics_file = NULL, input_params_file = NULL, distance_mode = NULL, max_mismatches = NULL, min_mismatch_delta = NULL, max_no_calls = NULL, minimum_base_quality = NULL, compression_level = NULL, create_md5_file = NULL, create_index = NULL, reference_sequence = NULL, tmp_dir = NULL, validation_stringency = NULL) {
  .bm_tool("IlluminaBasecallsToSam", list(BASECALLS_DIR = basecalls_dir, LANE = lane, READ_STRUCTURE = read_structure, RUN_BARCODE = run_barcode, BARCODES_DIR = barcodes_dir, OUTPUT = output, SAMPLE_ALIAS = sample_alias, READ_GROUP_ID = read_group_id, LIBRARY_NAME = library_name, SEQUENCING_CENTER = sequencing_center, RUN_START_DATE = run_start_date, PLATFORM = platform, INCLUDE_BC_IN_RG_TAG = include_bc_in_rg_tag, BARCODE_PARAMS = barcode_params, LIBRARY_PARAMS = library_params, ADAPTERS_TO_CHECK = adapters_to_check, FIVE_PRIME_ADAPTER = five_prime_adapter, THREE_PRIME_ADAPTER = three_prime_adapter, NUM_PROCESSORS = num_processors, FIRST_TILE = first_tile, TILE_LIMIT = tile_limit, PROCESS_SINGLE_TILE = process_single_tile, APPLY_EAMSS_FILTER = apply_eamss_filter, MAX_READS_IN_RAM_PER_TILE = max_reads_in_ram_per_tile, MAX_RECORDS_IN_RAM = max_records_in_ram, INCLUDE_NON_PF_READS = include_non_pf_reads, IGNORE_UNEXPECTED_BARCODES = ignore_unexpected_barcodes, MOLECULAR_INDEX_TAG = molecular_index_tag, MOLECULAR_INDEX_BASE_QUALITY_TAG = molecular_index_base_quality_tag, TAG_PER_MOLECULAR_INDEX = tag_per_molecular_index, BARCODE_POPULATION_STRATEGY = barcode_population_strategy, INCLUDE_BARCODE_QUALITY = include_barcode_quality, SORT = sort, MATCH_BARCODES_INLINE = match_barcodes_inline, METRICS_FILE = metrics_file, INPUT_PARAMS_FILE = input_params_file, DISTANCE_MODE = distance_mode, MAX_MISMATCHES = max_mismatches, MIN_MISMATCH_DELTA = min_mismatch_delta, MAX_NO_CALLS = max_no_calls, MINIMUM_BASE_QUALITY = minimum_base_quality, COMPRESSION_LEVEL = compression_level, CREATE_MD5_FILE = create_md5_file, CREATE_INDEX = create_index, REFERENCE_SEQUENCE = reference_sequence, TMP_DIR = tmp_dir, VALIDATION_STRINGENCY = validation_stringency))
}

#' BpmToNormalizationManifestCsv: converts an Illumina Bead Pool Manifest (.bpm) and
#' cluster file (.egt) into an Illumina normalization manifest (.bpm.csv) with GenTrain
#' scores and normalization IDs, as Picard's BpmToNormalizationManifestCsv does. Best
#' effort (tier D).
#' @param input character (Picard INPUT)
#' @param cluster_file character (Picard CLUSTER_FILE)
#' @param output character (Picard OUTPUT)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
bpm_to_normalization_manifest_csv <- function(input, cluster_file, output) {
  .bm_tool("BpmToNormalizationManifestCsv", list(INPUT = input, CLUSTER_FILE = cluster_file, OUTPUT = output))
}

#' CompareGtcFiles: compares two Illumina GTC files on the same BPM chip manifest,
#' ignoring variable dates and sample metadata and comparing float arrays to 3 decimal
#' places, as Picard's CompareGtcFiles does: exits 1 when they differ. Best effort (tier
#' D).
#' @param input character vector (Picard INPUT)
#' @param illumina_bead_pool_manifest_file character (Picard ILLUMINA_BEAD_POOL_MANIFEST_FILE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
compare_gtc_files <- function(input, illumina_bead_pool_manifest_file) {
  .bm_tool("CompareGtcFiles", list(INPUT = input, ILLUMINA_BEAD_POOL_MANIFEST_FILE = illumina_bead_pool_manifest_file))
}

#' CreateExtendedIlluminaManifest: creates an Extended Illumina Manifest (.extended.csv),
#' summary report, and optional bad-assays file from a standard Illumina text manifest
#' (.csv) for use by GtcToVcf, as Picard's CreateExtendedIlluminaManifest does. Best
#' effort (tier D).
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param report_file character (Picard REPORT_FILE)
#' @param bad_assays_file character (Picard BAD_ASSAYS_FILE)
#' @param flag_duplicates logical (Picard FLAG_DUPLICATES)
#' @param cluster_file character (Picard CLUSTER_FILE)
#' @param dbsnp_file character (Picard DBSNP_FILE)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param target_build character (Picard TARGET_BUILD)
#' @param supported_build character vector (Picard SUPPORTED_BUILD)
#' @param supported_reference_file character vector (Picard SUPPORTED_REFERENCE_FILE)
#' @param supported_chain_file character vector (Picard SUPPORTED_CHAIN_FILE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
create_extended_illumina_manifest <- function(input, output, report_file, bad_assays_file = NULL, flag_duplicates = NULL, cluster_file = NULL, dbsnp_file = NULL, reference_sequence, target_build = NULL, supported_build = NULL, supported_reference_file = NULL, supported_chain_file = NULL) {
  .bm_tool("CreateExtendedIlluminaManifest", list(INPUT = input, OUTPUT = output, REPORT_FILE = report_file, BAD_ASSAYS_FILE = bad_assays_file, FLAG_DUPLICATES = flag_duplicates, CLUSTER_FILE = cluster_file, DBSNP_FILE = dbsnp_file, REFERENCE_SEQUENCE = reference_sequence, TARGET_BUILD = target_build, SUPPORTED_BUILD = supported_build, SUPPORTED_REFERENCE_FILE = supported_reference_file, SUPPORTED_CHAIN_FILE = supported_chain_file))
}

#' GtcToVcf: converts an Illumina GTC file into a sorted VCF/VCF.GZ/BCF using an Extended
#' Illumina Manifest (.extended.csv), cluster file (.egt), Bead Pool Manifest (.bpm), and
#' GRCh37 reference sequence, as Picard's GtcToVcf does. Best effort (tier D).
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param extended_illumina_manifest character (Picard EXTENDED_ILLUMINA_MANIFEST)
#' @param cluster_file character (Picard CLUSTER_FILE)
#' @param illumina_bead_pool_manifest_file character (Picard ILLUMINA_BEAD_POOL_MANIFEST_FILE)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param sample_alias character (Picard SAMPLE_ALIAS)
#' @param expected_gender character (Picard EXPECTED_GENDER)
#' @param pipeline_version character (Picard PIPELINE_VERSION)
#' @param analysis_version_number integer (Picard ANALYSIS_VERSION_NUMBER)
#' @param gender_gtc character (Picard GENDER_GTC)
#' @param fingerprint_genotypes_vcf_file character (Picard FINGERPRINT_GENOTYPES_VCF_FILE)
#' @param do_not_allow_calls_on_zeroed_out_assays logical (Picard DO_NOT_ALLOW_CALLS_ON_ZEROED_OUT_ASSAYS)
#' @param compression_level integer (Picard COMPRESSION_LEVEL)
#' @param create_index logical (Picard CREATE_INDEX)
#' @param create_md5_file logical (Picard CREATE_MD5_FILE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
gtc_to_vcf <- function(input, output, extended_illumina_manifest, cluster_file, illumina_bead_pool_manifest_file, reference_sequence, sample_alias, expected_gender = NULL, pipeline_version = NULL, analysis_version_number = NULL, gender_gtc = NULL, fingerprint_genotypes_vcf_file = NULL, do_not_allow_calls_on_zeroed_out_assays = NULL, compression_level = NULL, create_index = NULL, create_md5_file = NULL) {
  .bm_tool("GtcToVcf", list(INPUT = input, OUTPUT = output, EXTENDED_ILLUMINA_MANIFEST = extended_illumina_manifest, CLUSTER_FILE = cluster_file, ILLUMINA_BEAD_POOL_MANIFEST_FILE = illumina_bead_pool_manifest_file, REFERENCE_SEQUENCE = reference_sequence, SAMPLE_ALIAS = sample_alias, EXPECTED_GENDER = expected_gender, PIPELINE_VERSION = pipeline_version, ANALYSIS_VERSION_NUMBER = analysis_version_number, GENDER_GTC = gender_gtc, FINGERPRINT_GENOTYPES_VCF_FILE = fingerprint_genotypes_vcf_file, DO_NOT_ALLOW_CALLS_ON_ZEROED_OUT_ASSAYS = do_not_allow_calls_on_zeroed_out_assays, COMPRESSION_LEVEL = compression_level, CREATE_INDEX = create_index, CREATE_MD5_FILE = create_md5_file))
}

#' VcfToAdpc: converts one or more genotyping-array VCFs into an Illumina adpc.bin binary
#' intensity file, a samples file, and a marker-count file, as Picard's VcfToAdpc does.
#' @param vcf character vector (Picard VCF)
#' @param output character (Picard OUTPUT)
#' @param samples_file character (Picard SAMPLES_FILE)
#' @param num_markers_file character (Picard NUM_MARKERS_FILE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
vcf_to_adpc <- function(vcf, output, samples_file, num_markers_file) {
  .bm_tool("VcfToAdpc", list(VCF = vcf, OUTPUT = output, SAMPLES_FILE = samples_file, NUM_MARKERS_FILE = num_markers_file))
}

#' CollectFastqMetrics: single-pass FASTQ quality control: yield, Q20/Q30, GC/N content,
#' per-cycle quality and base composition, FastQC cumulative adapter content by cycle,
#' overrepresented sequences (capped at 100,000 prefixes), and per-tile quality drops (not
#' a Picard tool).
#' @param fastq character (Picard FASTQ)
#' @param fastq2 character (Picard FASTQ2)
#' @param output character (Picard OUTPUT)
#' @param overrepresented_output character (Picard OVERREPRESENTED_OUTPUT)
#' @param tile_quality_output character (Picard TILE_QUALITY_OUTPUT)
#' @param adapter_sequence character vector (Picard ADAPTER_SEQUENCE)
#' @param adapter_kmer integer (Picard ADAPTER_KMER)
#' @param quality_format character (Picard QUALITY_FORMAT)
#' @param overrepresented_prefix_length integer (Picard OVERREPRESENTED_PREFIX_LENGTH)
#' @param overrepresented_min_pct numeric (Picard OVERREPRESENTED_MIN_PCT)
#' @param stop_after integer (Picard STOP_AFTER)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_fastq_metrics <- function(fastq, fastq2 = NULL, output = NULL, overrepresented_output = NULL, tile_quality_output = NULL, adapter_sequence = NULL, adapter_kmer = NULL, quality_format = NULL, overrepresented_prefix_length = NULL, overrepresented_min_pct = NULL, stop_after = NULL) {
  .bm_tool("CollectFastqMetrics", list(FASTQ = fastq, FASTQ2 = fastq2, OUTPUT = output, OVERREPRESENTED_OUTPUT = overrepresented_output, TILE_QUALITY_OUTPUT = tile_quality_output, ADAPTER_SEQUENCE = adapter_sequence, ADAPTER_KMER = adapter_kmer, QUALITY_FORMAT = quality_format, OVERREPRESENTED_PREFIX_LENGTH = overrepresented_prefix_length, OVERREPRESENTED_MIN_PCT = overrepresented_min_pct, STOP_AFTER = stop_after))
}

#' CollectVariantQcMetrics: single-pass VCF/BCF quality control matching bcftools stats
#' counts (records, SNPs, MNPs, indels, multiallelics, transitions/transversions,
#' indel-length distribution, and per-sample het/hom/missing/DP/GQ; not a Picard tool).
#' @param input character (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param pass_only logical (Picard PASS_ONLY)
#' @param sample character (Picard SAMPLE)
#' @param intervals character (Picard INTERVALS)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_variant_qc_metrics <- function(input, output = NULL, pass_only = NULL, sample = NULL, intervals = NULL) {
  .bm_tool("CollectVariantQcMetrics", list(INPUT = input, OUTPUT = output, PASS_ONLY = pass_only, SAMPLE = sample, INTERVALS = intervals))
}

#' CollectStratifiedConcordanceMetrics: benchmarks a call VCF against a truth VCF
#' stratified by variant type and indel size bin after parsimonious left-alignment and
#' trimming (not a Picard tool).
#' @param truth_vcf character (Picard TRUTH_VCF)
#' @param call_vcf character (Picard CALL_VCF)
#' @param output character (Picard OUTPUT)
#' @param truth_sample character (Picard TRUTH_SAMPLE)
#' @param call_sample character (Picard CALL_SAMPLE)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @param confident_regions character (Picard CONFIDENT_REGIONS)
#' @param pass_only logical (Picard PASS_ONLY)
#' @param match_genotype logical (Picard MATCH_GENOTYPE)
#' @param match_mode character (Picard MATCH_MODE)
#' @param haplotype_window integer (Picard HAPLOTYPE_WINDOW)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_stratified_concordance_metrics <- function(truth_vcf, call_vcf, output = NULL, truth_sample = NULL, call_sample = NULL, reference_sequence = NULL, confident_regions = NULL, pass_only = NULL, match_genotype = NULL, match_mode = NULL, haplotype_window = NULL) {
  .bm_tool("CollectStratifiedConcordanceMetrics", list(TRUTH_VCF = truth_vcf, CALL_VCF = call_vcf, OUTPUT = output, TRUTH_SAMPLE = truth_sample, CALL_SAMPLE = call_sample, REFERENCE_SEQUENCE = reference_sequence, CONFIDENT_REGIONS = confident_regions, PASS_ONLY = pass_only, MATCH_GENOTYPE = match_genotype, MATCH_MODE = match_mode, HAPLOTYPE_WINDOW = haplotype_window))
}

#' CollectIdentityMetrics: computes sample SNP identity counts over common autosomal
#' sites, writes a portable SiteCounts sketch for relatedness checks, and optionally
#' compares against another sketch (not a Picard tool).
#' @param input character (Picard INPUT)
#' @param sites character (Picard SITES)
#' @param build character (Picard BUILD)
#' @param sketch_output character (Picard SKETCH_OUTPUT)
#' @param compare_sketch character (Picard COMPARE_SKETCH)
#' @param sample_name character (Picard SAMPLE_NAME)
#' @param min_mapping_q integer (Picard MIN_MAPPING_Q)
#' @param min_base_q integer (Picard MIN_BASE_Q)
#' @param min_depth integer (Picard MIN_DEPTH)
#' @param stop_after integer (Picard STOP_AFTER)
#' @param output character (Picard OUTPUT)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @param assume_sorted logical (Picard ASSUME_SORTED)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_identity_metrics <- function(input, sites = NULL, build = NULL, sketch_output = NULL, compare_sketch = NULL, sample_name = NULL, min_mapping_q = NULL, min_base_q = NULL, min_depth = NULL, stop_after = NULL, output = NULL, validation_stringency = NULL, assume_sorted = NULL, reference_sequence = NULL) {
  .bm_tool("CollectIdentityMetrics", list(INPUT = input, SITES = sites, BUILD = build, SKETCH_OUTPUT = sketch_output, COMPARE_SKETCH = compare_sketch, SAMPLE_NAME = sample_name, MIN_MAPPING_Q = min_mapping_q, MIN_BASE_Q = min_base_q, MIN_DEPTH = min_depth, STOP_AFTER = stop_after, OUTPUT = output, VALIDATION_STRINGENCY = validation_stringency, ASSUME_SORTED = assume_sorted, REFERENCE_SEQUENCE = reference_sequence))
}

#' CollectContaminationMetrics: estimates DNA sample contamination (FREEMIX) via maximum
#' likelihood over common biallelic SNPs; reports INCOMPLETE under MIN_SITES (default
#' 5,000; not a Picard tool).
#' @param input character (Picard INPUT)
#' @param sites character (Picard SITES)
#' @param build character (Picard BUILD)
#' @param sample_name character (Picard SAMPLE_NAME)
#' @param min_mapping_q integer (Picard MIN_MAPPING_Q)
#' @param min_base_q integer (Picard MIN_BASE_Q)
#' @param min_depth integer (Picard MIN_DEPTH)
#' @param min_sites integer (Picard MIN_SITES)
#' @param error_rate numeric (Picard ERROR_RATE)
#' @param stop_after integer (Picard STOP_AFTER)
#' @param output character (Picard OUTPUT)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @param assume_sorted logical (Picard ASSUME_SORTED)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_contamination_metrics <- function(input, sites = NULL, build = NULL, sample_name = NULL, min_mapping_q = NULL, min_base_q = NULL, min_depth = NULL, min_sites = NULL, error_rate = NULL, stop_after = NULL, output = NULL, validation_stringency = NULL, assume_sorted = NULL, reference_sequence = NULL) {
  .bm_tool("CollectContaminationMetrics", list(INPUT = input, SITES = sites, BUILD = build, SAMPLE_NAME = sample_name, MIN_MAPPING_Q = min_mapping_q, MIN_BASE_Q = min_base_q, MIN_DEPTH = min_depth, MIN_SITES = min_sites, ERROR_RATE = error_rate, STOP_AFTER = stop_after, OUTPUT = output, VALIDATION_STRINGENCY = validation_stringency, ASSUME_SORTED = assume_sorted, REFERENCE_SEQUENCE = reference_sequence))
}

#' CollectRelatednessMetrics: computes pairwise KING-robust relatedness, IBS0/IBS1/IBS2,
#' concordance, and identity LOD across explicitly listed SiteCounts sketch files (never
#' discovers directories or stores state; not a Picard tool).
#' @param input character vector (Picard INPUT)
#' @param output character (Picard OUTPUT)
#' @param min_depth integer (Picard MIN_DEPTH)
#' @param min_shared_sites integer (Picard MIN_SHARED_SITES)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_relatedness_metrics <- function(input, output = NULL, min_depth = NULL, min_shared_sites = NULL) {
  .bm_tool("CollectRelatednessMetrics", list(INPUT = input, OUTPUT = output, MIN_DEPTH = min_depth, MIN_SHARED_SITES = min_shared_sites))
}

#' CollectFragmentMetrics: computes cfDNA fragmentomics metrics: fragment-length
#' distribution (reusing CollectInsertSizeMetrics), short/mononucleosome/dinucleosome
#' ratios, and 5' 4-mer end-motif diversity (not a Picard tool).
#' @param input character (Picard INPUT)
#' @param end_motif_output character (Picard END_MOTIF_OUTPUT)
#' @param sample_name character (Picard SAMPLE_NAME)
#' @param include_duplicates logical (Picard INCLUDE_DUPLICATES)
#' @param short_min integer (Picard SHORT_MIN)
#' @param short_max integer (Picard SHORT_MAX)
#' @param long_min integer (Picard LONG_MIN)
#' @param long_max integer (Picard LONG_MAX)
#' @param dinuc_min integer (Picard DINUC_MIN)
#' @param dinuc_max integer (Picard DINUC_MAX)
#' @param stop_after integer (Picard STOP_AFTER)
#' @param output character (Picard OUTPUT)
#' @param validation_stringency character (Picard VALIDATION_STRINGENCY)
#' @param assume_sorted logical (Picard ASSUME_SORTED)
#' @param reference_sequence character (Picard REFERENCE_SEQUENCE)
#' @return the data.frame of the first metrics file; attribute `documents` holds every file, `reply` the call's reply.
#' @export
collect_fragment_metrics <- function(input, end_motif_output = NULL, sample_name = NULL, include_duplicates = NULL, short_min = NULL, short_max = NULL, long_min = NULL, long_max = NULL, dinuc_min = NULL, dinuc_max = NULL, stop_after = NULL, output = NULL, validation_stringency = NULL, assume_sorted = NULL, reference_sequence = NULL) {
  .bm_tool("CollectFragmentMetrics", list(INPUT = input, END_MOTIF_OUTPUT = end_motif_output, SAMPLE_NAME = sample_name, INCLUDE_DUPLICATES = include_duplicates, SHORT_MIN = short_min, SHORT_MAX = short_max, LONG_MIN = long_min, LONG_MAX = long_max, DINUC_MIN = dinuc_min, DINUC_MAX = dinuc_max, STOP_AFTER = stop_after, OUTPUT = output, VALIDATION_STRINGENCY = validation_stringency, ASSUME_SORTED = assume_sorted, REFERENCE_SEQUENCE = reference_sequence))
}
