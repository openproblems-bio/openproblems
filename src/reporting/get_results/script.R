## VIASH START
raw_dir <- "resources_test/openproblems/task_results_v4/raw"
processed_dir <- "resources_test/openproblems/task_results_v4/processed"

par <- list(
  # Inputs
  input_scores = paste0(raw_dir, "/score_uns.yaml"),
  input_trace = paste0(raw_dir, "/trace.txt"),
  input_runs = NULL,
  input_dataset_info = paste0(processed_dir, "/dataset_info.json"),
  input_method_info = paste0(processed_dir, "/method_info.json"),
  input_metric_info = paste0(processed_dir, "/metric_info.json"),
  # Outputs
  output = paste0(processed_dir, "/results.json")
)
## VIASH END

################################################################################
#                               FUNCTIONS
################################################################################

`%||%` <- rlang::`%||%`

parse_exit_code <- function(exit_codes) {
  exit_codes <- as.integer(exit_codes)
  # Set missing exit codes to -1 for "Unknown error"
  exit_codes[is.na(exit_codes)] <- -1L
  exit_codes
}

# Parse Nextflow durations (e.g. "850ms", "2.1s", "1m 1s", "1d 2h 3m") to seconds.
# The units are parsed explicitly: lubridate::duration() reads "1m" as a month,
# and after toupper() it reads "850MS" as 850 minutes and 1 second.
parse_duration <- function(durations) {
  unit_secs <- c(ms = 0.001, s = 1, m = 60, h = 60 * 60, d = 24 * 60 * 60)

  purrr::map_dbl(durations, function(.duration) {
    if (is.na(.duration)) {
      return(NA_real_)
    }

    parts <- stringr::str_match_all(
      .duration,
      "([0-9]+(?:\\.[0-9]+)?)\\s*(ms|s|m|h|d)(?![a-z])"
    )[[1]]
    unparsed <- stringr::str_remove_all(
      .duration,
      "([0-9]+(?:\\.[0-9]+)?)\\s*(ms|s|m|h|d)(?![a-z])|\\s"
    )

    if (nrow(parts) == 0 || nzchar(unparsed)) {
      warning(
        "Unable to parse duration '", .duration, "', setting to NA",
        immediate. = TRUE,
        call. = FALSE
      )
      return(NA_real_)
    }

    sum(as.numeric(parts[, 2]) * unit_secs[parts[, 3]])
  })
}

parse_cpu_pct <- function(cpu_pcts) {
  cpu_pcts |>
    stringr::str_remove(" *%") |>
    as.numeric()
}

parse_memory <- function(memories) {
  values <- memories |>
    stringr::str_remove("[[:blank:][:alpha:]]+") |>
    as.numeric()

  units <- stringr::str_remove(memories, "[[:digit:]\\.[:blank:]]+")

  multipliers <- dplyr::case_when(
    units == "TB" ~ 1024 * 1024,
    units == "GB" ~ 1024,
    units == "MB" ~ 1,
    units == "KB" ~ 1 / 1024,
    units == "B" ~ 1 / 1024 / 1024,
    TRUE ~ NA
  )

  (values * multipliers) |>
    ceiling() |>
    as.integer()
}

missing_to_empty <- function(
  values,
  mode = c("character", "numeric", "integer")
) {
  mode <- match.arg(mode)

  if (is.null(values) || (length(values) == 1 && is.na(values))) {
    switch(
      mode,
      character = character(0),
      numeric = numeric(0),
      integer = integer(0)
    )
  } else {
    values
  }
}

map_missing_to_empty <- function(
  values_list,
  mode = c("character", "numeric")
) {
  purrr::map(values_list, missing_to_empty, mode = mode)
}

# The results of a benchmark, from the runs it attempted as its workflow recorded
# them in `runs.yaml`. Each run says which dataset, method and parameter set it
# belongs to, and a metric run points to the method run whose output it scored
# (`parent_run_id`), so nothing needs to be matched by name.
results_from_runs <- function(path, metric_info) {
  runs <- yaml::read_yaml(path)
  method_runs <- purrr::keep(runs, \(.r) .r$step != "metric")
  metric_runs <- purrr::keep(runs, \(.r) .r$step == "metric")

  # the names of the metrics a metric component computes
  metric_names_of <- function(component) {
    metric_info |>
      purrr::keep(\(.m) identical(.m$component_name, component)) |>
      purrr::map_chr("name")
  }

  # whether a run succeeded, its exit code and the resources it used. a value
  # that was not recorded becomes an empty vector.
  run_stats <- function(run) {
    resources <- run$resources %||% list()
    as_number <- \(.v) if (is.null(.v)) numeric(0) else as.numeric(.v)
    as_mb <- \(.v) as.integer(ceiling(as_number(.v)))
    succeeded <- identical(run$status, "succeeded")
    # -1 means the exit code is unknown
    exit_code <- run$exit_code %||% if (succeeded) 0L else -1L
    list(
      succeeded = succeeded,
      run_exit_code = list(as.integer(exit_code)),
      run_duration_secs = list(as_number(resources$duration_secs)),
      run_cpu_pct = list(as_number(resources$cpu_pct)),
      run_peak_memory_mb = list(as_mb(resources$peak_memory_mb)),
      run_disk_read_mb = list(as_mb(resources$disk_read_mb)),
      run_disk_write_mb = list(as_mb(resources$disk_write_mb))
    )
  }

  # one row per method run, with the scores of the metric runs on its output
  purrr::map_dfr(method_runs, \(.method) {
    metric_runs_of_method <- metric_runs |>
      purrr::keep(\(.r) identical(.r$parent_run_id, .method$run_id))

    scores <- metric_runs_of_method |>
      purrr::map_dfr(\(.r) {
        tibble::tibble(
          metric_name = as.character(unlist(.r$metric_ids)),
          metric_value = purrr::map_dbl(
            .r$metric_values %||% list(),
            \(.v) .v %||% NA_real_
          )
        )
      })
    scores <- dplyr::bind_rows(
      tibble::tibble(metric_name = character(0), metric_value = numeric(0)),
      scores
    ) |>
      dplyr::filter(is.finite(metric_value)) |>
      dplyr::arrange(metric_name)

    metric_components <- metric_runs_of_method |>
      purrr::map_dfr(\(.r) {
        tibble::tibble(
          component_name = .r$metric_component,
          metric_names = list(metric_names_of(.r$metric_component)),
          !!!run_stats(.r)
        )
      })

    # unbox scalar paramset values, otherwise write_json emits them as arrays
    paramset <- purrr::map(.method$paramset, \(.v) {
      if (is.atomic(.v) && length(.v) == 1) jsonlite::unbox(.v) else .v
    })

    tibble::tibble(
      dataset_name = .method$dataset_id,
      method_name = .method$method_id,
      paramset_name = .method$paramset_name %||% NA_character_,
      paramset = list(if (is.null(.method$paramset)) NULL else paramset),
      !!!run_stats(.method),
      metric_names = list(scores$metric_name),
      metric_values = list(scores$metric_value),
      metric_components = list(metric_components)
    )
  })
}
################################################################################
#                              MAIN SCRIPT
################################################################################

cat("====== Get results ======\n")

cat("\n>>> Reading input files...\n")
cat("Reading method info from '", par$input_method_info, "'...\n", sep = "")
method_info <- jsonlite::read_json(par$input_method_info)
method_names <- purrr::map_chr(method_info, "name")
cat("Reading dataset info from '", par$input_dataset_info, "'...\n", sep = "")
dataset_info <- jsonlite::read_json(par$input_dataset_info)
dataset_names <- purrr::map_chr(dataset_info, "name")
cat("Reading metric info from '", par$input_metric_info, "'...\n", sep = "")
metric_info <- jsonlite::read_json(par$input_metric_info)
metric_components <- unique(purrr::map_chr(metric_info, "component_name"))

if (!is.null(par$input_runs)) {
  cat("Reading runs from '", par$input_runs, "'...\n", sep = "")
  results <- results_from_runs(par$input_runs, metric_info)
  if (nrow(results) == 0) {
    stop("No method runs found, please check the `runs.yaml` file", call. = FALSE)
  }
} else {
  # Without the runs, the results are put together from the scores and the
  # trace, by matching the names of the processes in the trace.
  if (is.null(par$input_scores) || is.null(par$input_trace)) {
    stop(
      "Either `--input_runs` or both `--input_scores` and `--input_trace` are required",
      call. = FALSE
    )
  }
  cat("Reading scores from '", par$input_scores, "'...\n", sep = "")
  score_entries <- yaml::yaml.load_file(par$input_scores) |>
    purrr::keep(\(.x) {
      if (!("metric_ids") %in% names(.x) || is.null(.x$metric_ids)) {
        warning(
          "Skipping score entry without 'metric_ids': ",
          jsonlite::toJSON(.x, auto_unbox = TRUE),
          immediate. = TRUE
        )
        return(FALSE)
      }
      TRUE
    })

  scores <- score_entries |>
    purrr::map_dfr(\(.x) {
      if (!("metric_values") %in% names(.x)) {
        .x$metric_values <- NA_real_
      }

      .x[c("dataset_id", "method_id", "metric_ids", "metric_values")] |>
        tibble::as_tibble() |>
        dplyr::mutate(paramset_name = .x$paramset_name %||% NA_character_)
    }) |>
    dplyr::rename(
      dataset_name = dataset_id,
      method_name = method_id,
      metric_name = metric_ids,
      metric_value = metric_values
    )

  # Per score entry: the parameter set it belongs to, and the Nextflow tags of the
  # processes that produced it. A task whose "method" is a whole sub-workflow cannot be
  # identified from the process tag alone -- an upstream process is shared by every
  # downstream path branching off it -- so it may name its processes here instead.
  run_index <- score_entries |>
    purrr::map_dfr(\(.x) {
      # unbox scalar paramset values, otherwise write_json emits them as arrays
      paramset <- purrr::map(.x$paramset, \(.v) {
        if (is.atomic(.v) && length(.v) == 1) jsonlite::unbox(.v) else .v
      })
      tibble::tibble(
        dataset_name = .x$dataset_id,
        method_name = .x$method_id,
        paramset_name = .x$paramset_name %||% NA_character_,
        paramset = list(if (is.null(.x$paramset)) NULL else paramset),
        run_ids = list(as.character(unlist(.x$run_ids) %||% character(0))),
        metric_component = .x$metric_component %||% NA_character_,
        metric_run_id = .x$metric_run_id %||% NA_character_
      )
    })

  use_run_ids <- nrow(run_index) > 0 &&
    any(lengths(run_index$run_ids) > 0)

  if (use_run_ids) {
    cat("Scores name their own processes; using those to attribute the trace.\n")
  }

  if (nrow(scores) == 0 || (nrow(scores) > 0 && all(is.na(scores$metric_value)))) {
    stop(
      "No valid scores found, please check the `score_uns.yaml` file",
      call. = FALSE
    )
  }

  if (!all(unique(scores$method_name) %in% method_names)) {
    not_matched <- setdiff(unique(scores$method_name), method_names)

    warning(
      "Some method names in scores do not match method info: ",
      paste(not_matched, collapse = ", "),
      "\n Attempting to map method names.",
      immediate. = TRUE,
      call. = FALSE
    )

    scores_methods <- unique(scores$method_name)
    methods_map <- purrr::map_chr(scores_methods, function(.method) {
      if (.method %in% method_names) {
        return(.method)
      }

      mapped <- method_names[stringr::str_detect(.method, method_names)][1]
      warning(
        "Mapping method '", .method, "' to '", mapped, "'",
        immediate. = TRUE,
        call. = FALSE
      )

      mapped
    }) |>
      purrr::set_names(scores_methods)

    scores$method_name <- methods_map[scores$method_name]
    run_index$method_name <- methods_map[run_index$method_name]
  }

  cat("Reading execution trace from '", par$input_trace, "'...\n", sep = "")
  trace <- readr::read_tsv(
    par$input_trace,
    col_types = readr::cols(
      task_id = readr::col_integer(),
      submit = readr::col_datetime(),
      .default = readr::col_character(),
    ),
    na = c("", "-", "NA")
  ) |>
    # Only keep the most recent run of each process
    dplyr::group_by(name) |>
    dplyr::slice_max(submit) |>
    dplyr::ungroup() |>
    # Separate process name and id
    dplyr::mutate(name_copy = name) |>
    tidyr::separate_wider_delim(
      name_copy,
      " ",
      names = c("process", "id"),
      too_many = "merge"
    ) |>
    dplyr::mutate(id = stringr::str_remove_all(id, "\\(|\\)")) |>
    # Parse resources
    dplyr::mutate(
      run_exit_code = parse_exit_code(exit),
      run_duration_secs = parse_duration(realtime),
      run_cpu_pct = parse_cpu_pct(`%cpu`),
      run_peak_memory_mb = parse_memory(peak_vmem),
      run_disk_read_mb = parse_memory(rchar),
      run_disk_write_mb = parse_memory(wchar)
    )

  if (!use_run_ids) {
    # Split the process tag: "<dataset>.<method>[.<paramset>][.<metric>]"
    trace <- trace |>
      tidyr::separate_wider_delim(
        id,
        delim = ".",
        names = c("dataset_name", "method_name", "tag_rest"),
        too_few = "align_start",
        too_many = "merge"
      ) |>
      dplyr::mutate(
        metric_component = stringr::str_extract(tag_rest, "[^.]+$"),
        metric_component = dplyr::if_else(
          metric_component %in% metric_components,
          metric_component,
          NA_character_
        ),
        paramset_name = dplyr::if_else(
          is.na(metric_component),
          tag_rest,
          stringr::str_remove(tag_rest, "\\.?[^.]+$")
        ),
        paramset_name = dplyr::na_if(paramset_name, "")
      )

    # The rest of a method process tag is only a parameter set if the method is known
    # to have it: a variant in its config, or a parameter set in the scores. Otherwise
    # it is something else, e.g. a metric component that is not in the metric info.
    known_paramsets <- dplyr::bind_rows(
      purrr::map_dfr(method_info, \(.method) {
        tibble::tibble(
          method_name = .method$name,
          paramset_name = names(.method$additional_info$variants) %||%
            character(0)
        )
      }),
      dplyr::select(run_index, method_name, paramset_name)
    ) |>
      dplyr::filter(!is.na(paramset_name)) |>
      dplyr::distinct() |>
      dplyr::mutate(known_paramset = TRUE)

    trace <- trace |>
      dplyr::left_join(known_paramsets, by = c("method_name", "paramset_name")) |>
      dplyr::mutate(
        unknown_tag = method_name %in% method_names &
          is.na(metric_component) &
          !is.na(paramset_name) &
          is.na(known_paramset)
      )
    if (any(trace$unknown_tag)) {
      unknown_tags <- unique(trace$name[trace$unknown_tag])
      warning(
        "Leaving out processes whose tag isn't a known parameter set or metric ",
        "component: ",
        paste(utils::head(unknown_tags, 10), collapse = ", "),
        if (length(unknown_tags) > 10) {
          paste0(" (and ", length(unknown_tags) - 10, " more)")
        },
        immediate. = TRUE,
        call. = FALSE
      )
    }

    trace <- trace |>
      dplyr::filter(!unknown_tag) |>
      # Only keep method and metric processes
      dplyr::filter(
        method_name %in% method_names | metric_component %in% metric_components
      ) |>
      dplyr::select(
        name,
        process,
        dataset_name,
        method_name,
        paramset_name,
        metric_component,
        tidyselect::starts_with("run_")
      )

    # Dataset names in the trace may have normalisations appended, map back to the name
    process_datasets <- unique(trace$dataset_name)
    dataset_map <- purrr::map_chr(process_datasets, function(.dataset) {
      if (.dataset %in% dataset_names) {
        .dataset
      } else {
        dataset_names[stringr::str_detect(.dataset, dataset_names)][1]
      }
    }) |>
      purrr::set_names(process_datasets)

    if (any(is.na(dataset_map))) {
      not_matched <- process_datasets[is.na(dataset_map)]
      stop(
        "Failed to match some dataset names in trace to dataset info: ",
        paste(not_matched, collapse = ", "),
        call. = FALSE
      )
    }

    trace$dataset_name <- dataset_map[trace$dataset_name]
  } else {
    # The scores name their own processes, so attribute each trace row by exact tag.
    trace <- trace |>
      dplyr::select(name, process, id, tidyselect::starts_with("run_"))

    method_tags <- run_index |>
      dplyr::select(dataset_name, method_name, paramset_name, run_ids) |>
      tidyr::unnest(run_ids) |>
      dplyr::distinct() |>
      dplyr::rename(id = run_ids)

    metric_tags <- run_index |>
      dplyr::filter(!is.na(metric_run_id)) |>
      dplyr::select(
        dataset_name,
        method_name,
        paramset_name,
        metric_component,
        id = metric_run_id
      ) |>
      dplyr::distinct()

    unmatched <- setdiff(
      c(method_tags$id, metric_tags$id),
      trace$id
    )
    if (length(unmatched) > 0) {
      warning(
        "Some processes named by the scores are absent from the trace: ",
        paste(utils::head(unmatched, 10), collapse = ", "),
        if (length(unmatched) > 10) paste0(" (and ", length(unmatched) - 10, " more)"),
        immediate. = TRUE,
        call. = FALSE
      )
    }
  }

  cat("\n>>> Extracting resources...\n")

  summarise_resources <- function(df, group_cols) {
    df |>
      dplyr::group_by(dplyr::across(tidyselect::all_of(group_cols))) |>
      dplyr::summarise(
        run_exit_code = list(run_exit_code),
        run_duration_secs = list(run_duration_secs),
        run_cpu_pct = list(run_cpu_pct),
        run_peak_memory_mb = list(run_peak_memory_mb),
        run_disk_read_mb = list(run_disk_read_mb),
        run_disk_write_mb = list(run_disk_write_mb),
        .groups = "drop"
      ) |>
      dplyr::mutate(
        succeeded = purrr::map_lgl(run_exit_code, ~ all(.x == 0)),
        run_exit_code = map_missing_to_empty(run_exit_code, mode = "integer"),
        run_duration_secs = map_missing_to_empty(
          run_duration_secs,
          mode = "numeric"
        ),
        run_cpu_pct = map_missing_to_empty(run_cpu_pct, mode = "numeric"),
        run_peak_memory_mb = map_missing_to_empty(
          run_peak_memory_mb,
          mode = "numeric"
        ),
        run_disk_read_mb = map_missing_to_empty(
          run_disk_read_mb,
          mode = "numeric"
        ),
        run_disk_write_mb = map_missing_to_empty(
          run_disk_write_mb,
          mode = "numeric"
        )
      ) |>
      dplyr::relocate(succeeded, .after = method_name)
  }

  # Results are keyed by parameter set as well as by method, so that a method run with
  # several parameter sets contributes one row per set rather than merging them.
  result_keys <- c("dataset_name", "method_name", "paramset_name")

  if (use_run_ids) {
    method_trace <- method_tags |>
      dplyr::inner_join(trace, by = "id", relationship = "many-to-many")
    metric_trace <- metric_tags |>
      dplyr::inner_join(trace, by = "id", relationship = "many-to-many")
  } else {
    method_trace <- trace |>
      dplyr::filter(
        method_name %in% method_names,
        is.na(metric_component)
      )
    metric_trace <- trace |>
      dplyr::filter(metric_component %in% metric_components)
  }

  cat("Extracting method resources...\n", sep = "")
  method_resources <- summarise_resources(method_trace, result_keys)

  cat("Extracting metric resources...\n", sep = "")
  metric_resources <- summarise_resources(
    metric_trace,
    c(result_keys, "metric_component")
  )

  cat("\n>>> Summarising results...\n")
  metric_component_names <- purrr::map_chr(metric_info, "component_name")
  metric_component_map <- purrr::map_chr(metric_info, "name") |>
    purrr::set_names(metric_component_names)

  # Look up parameter sets by method, so that failed runs get their parameters too
  paramset_keys <- c("method_name", "paramset_name")
  paramset_values <- run_index |>
    dplyr::select(tidyselect::all_of(paramset_keys), paramset) |>
    dplyr::distinct(dplyr::across(tidyselect::all_of(paramset_keys)), .keep_all = TRUE)

  results <- scores |>
    # There shouldn't be any but remove missing/NaN values just in case
    dplyr::filter(
      !is.na(metric_value) & is.finite(metric_value)
    ) |>
    dplyr::arrange(dataset_name, method_name, paramset_name, metric_name) |>
    dplyr::group_by(dataset_name, method_name, paramset_name) |>
    dplyr::summarise(
      metric_names = list(metric_name),
      metric_values = list(metric_value),
      .groups = "drop"
    ) |>
    dplyr::full_join(method_resources, by = result_keys) |>
    dplyr::mutate(
      metric_components = purrr::pmap(
        list(dataset_name, method_name, paramset_name),
        function(.dataset, .method, .paramset) {
          metric_resources |>
            dplyr::filter(
              dataset_name == .dataset,
              method_name == .method,
              (is.na(paramset_name) & is.na(.paramset)) | paramset_name == .paramset
            ) |>
            dplyr::mutate(
              metric_names = purrr::map(metric_component, function(.component) {
                metric_component_map[names(metric_component_map) == .component]
              })
            ) |>
            dplyr::select(
              component_name = metric_component,
              metric_names,
              succeeded,
              tidyselect::starts_with("run_")
            )
        }
      )
    ) |>
    dplyr::left_join(paramset_values, by = paramset_keys) |>
    dplyr::mutate(
      metric_names = map_missing_to_empty(metric_names, mode = "character"),
      metric_values = map_missing_to_empty(metric_values, mode = "numeric"),
      # A row whose processes are not in the trace under its parameter set gets empty
      # run stats rather than nulls the schema rejects.
      run_exit_code = map_missing_to_empty(run_exit_code, mode = "integer"),
      run_duration_secs = map_missing_to_empty(run_duration_secs, mode = "numeric"),
      run_cpu_pct = map_missing_to_empty(run_cpu_pct, mode = "numeric"),
      run_peak_memory_mb = map_missing_to_empty(
        run_peak_memory_mb,
        mode = "numeric"
      ),
      run_disk_read_mb = map_missing_to_empty(run_disk_read_mb, mode = "numeric"),
      run_disk_write_mb = map_missing_to_empty(
        run_disk_write_mb,
        mode = "numeric"
      )
    ) |>
    # A row can only come from a metric that ran on this method's output, so treat a
    # missing trace match as success rather than emitting a null the schema rejects.
    dplyr::mutate(succeeded = dplyr::coalesce(succeeded, TRUE)) |>
    dplyr::select(
      dataset_name,
      method_name,
      paramset_name,
      paramset,
      succeeded,
      tidyselect::starts_with("run_"),
      metric_names,
      metric_values,
      metric_components
    )
}

dplyr::glimpse(results)

cat("\n>>> Writing output files...\n")
cat("Writing results to '", par$output, "'...\n", sep = "")
jsonlite::write_json(
  results,
  par$output,
  pretty = TRUE,
  null = "null",
  na = "null",
  # write metric values at full precision instead of the default 4 decimals
  digits = NA
)

cat("\n>>> Validating output against schema...\n")
results_schemas <- file.path(meta$resources_dir, "schemas", "results_v4")
ajv_args <- paste(
  "validate",
  "--spec draft2020",
  "--strict=false",
  "-s",
  file.path(results_schemas, "results.json"),
  "-d",
  par$output
)

cat("Running validation command:", "ajv", ajv_args, "\n")
cat("Output:\n")
validation_result <- system2("ajv", ajv_args)

if (validation_result == 0) {
  cat("JSON validation passed successfully!\n")
} else {
  cat("JSON validation failed!\n")
  stop("Output JSON does not conform to schema")
}

cat("\n>>> Done!\n")
