#' Dinamica Utility Functions
#'
#' Interact with Dinamica from R, see **Functions** section below.
#'
#' @name util_dinamica
NULL

#' @describeIn util_dinamica Check that Dinamica EGO is installed and configured as the
#' `install-dinamica` vignette describes. Problems that stop evoland.plus from running Dinamica
#' at all (platform, `DinamicaConsole` on the `PATH`, `DINAMICA_EGO_8_HOME`, its libraries
#' and their loader) are *required*; those that make a run fail inside Dinamica
#' (configuration file, Dinamica's R package) are *recommended*. `DINAMICA_EGO_8_TEMP_DIR`
#' is not checked: Dinamica sets it for each R process it starts, and a value set by the user
#' breaks that coupling.
#' @param quiet bool, suppress the message summarising the result?
#' @return `check_dinamica()`: a list with character vectors `required` and `recommended`
#' naming the problems found, invisibly; both are empty for a complete setup.
#' @export
check_dinamica <- function(quiet = FALSE) {
  sysinfo <- Sys.info()
  home <- Sys.getenv("DINAMICA_EGO_8_HOME")

  required <- c(
    "evoland.plus runs Dinamica EGO on Linux x86-64 only" = {
      sysinfo[["sysname"]] == "Linux" && sysinfo[["machine"]] %in% c("x86_64", "amd64")
    },
    "`DinamicaConsole` is not on the PATH" = nzchar(Sys.which("DinamicaConsole")),
    "`DINAMICA_EGO_8_HOME` is not set to an existing directory" = {
      nzchar(home) && dir.exists(home)
    },
    "Dinamica's libraries are not in `$DINAMICA_EGO_8_HOME/usr/lib`" = {
      nzchar(home) && dir.exists(file.path(home, "usr", "lib"))
    },
    "Dinamica's loader `$DINAMICA_EGO_8_HOME/usr/lib/ld-linux-x86-64.so.2` is not executable" = {
      loader <- file.path(home, "usr", "lib", "ld-linux-x86-64.so.2")
      !file.exists(loader) || file.access(loader, 1L) == 0L
    }
  )
  recommended <- c(
    "`~/.dinamica_ego_8.conf` does not exist" = {
      file.exists(path.expand("~/.dinamica_ego_8.conf"))
    },
    "Dinamica's R package is not installed" = nzchar(system.file(package = "Dinamica"))
  )
  problems <- list(
    required = names(required)[!required],
    recommended = names(recommended)[!recommended]
  )

  if (!quiet) {
    message(format_dinamica_problems(problems))
  }
  invisible(problems)
}

format_dinamica_problems <- function(problems) {
  if (length(unlist(problems)) == 0L) {
    return("Dinamica EGO setup looks complete")
  }
  paste0(
    "Dinamica EGO setup is incomplete:\n",
    paste0("  - ", unlist(problems), collapse = "\n"),
    "\nSee vignette(\"install-dinamica\", package = \"evoland.plus\")"
  )
}

# Stop early, before predicting or writing inputs, if Dinamica cannot run at all; warn if
# a run is likely to fail inside Dinamica
require_dinamica <- function(allow_fallback = TRUE, warn = TRUE) {
  if (allow_fallback && isTRUE(getOption("evoland.plus.dinamica_fallback"))) {
    return(invisible(NULL))
  }
  problems <- check_dinamica(quiet = TRUE)
  if (length(problems[["required"]]) > 0L) {
    stop(format_dinamica_problems(problems), call. = FALSE)
  }
  if (warn && length(problems[["recommended"]]) > 0L) {
    warning(format_dinamica_problems(problems), call. = FALSE)
  }
  invisible(NULL)
}

#' @describeIn util_dinamica Execute a Dinamica .ego file using `DinamicaConsole`. Dinamica's
#' AppImage bundles its own libraries, including a glibc newer than most systems'. Where it
#' ships its dynamic loader (`$DINAMICA_EGO_8_HOME/usr/lib/ld-linux-x86-64.so.2`),
#' `DinamicaConsole` is run through that loader, so that only Dinamica uses the bundled
#' libraries; on `LD_LIBRARY_PATH` they would break every system binary started alongside it.
#' @param model_path Path to the .ego model file to run. Any submodels must be included
#' in a directory of the exact form `basename(modelpath)_ego_Submodels`, [see
#' wiki](https://csr.ufmg.br/dinamica/dokuwiki/doku.php?id=submodels)
#' @param log_level Logging level (1-7, default NULL)
#' @param additional_args Additional arguments to pass to DinamicaConsole, see
#' `DinamicaConsole -help`. Options that control randomness and parallelism include
#' `-predefined-seed` (use a built-in seed instead of a time-based one), `-processors=1`,
#' `-disable-parallel-functors`, `-disable-parallel-map-load` and
#' `-disable-parallel-steps`. Even all of these together do not make a run reproducible: as
#' of Dinamica 8.14.1, the same model with the same inputs still allocates differently on
#' each run (see ethzplus/evoland.plus#104).
#' @param write_logfile bool, write stdout&stderr to a file?
#' @param echo bool, direct echo to console?
#' @noRd
exec_dinamica <- function(
  model_path,
  log_level = NULL,
  additional_args = NULL,
  write_logfile = TRUE,
  echo = FALSE
) {
  require_suggested("processx", "run Dinamica EGO")
  # the entry points have warned about recommended settings already
  require_dinamica(allow_fallback = FALSE, warn = FALSE)
  args <- character()
  if (!is.null(log_level)) {
    args <- c(args, paste0("-log-level ", log_level))
  }
  if (!is.null(additional_args)) {
    args <- c(args, additional_args)
  }
  args <- c(args, model_path)
  command <- c(dinamica_console_command(), args)

  if (write_logfile) {
    logfile_path <- file.path(
      dirname(model_path),
      format(Sys.time(), "%Y-%m-%d_%Hh%Mm%Ss_dinamica.log")
    )
    message("Logging to ", logfile_path)

    # Use bash process substitution with sed to strip ANSI codes and tee to logfile
    res <- processx::run(
      command = "bash",
      args = c(
        "-c",
        sprintf(
          paste(
            "set -o pipefail;", # propagate dinamica fails to end of pipe
            "stdbuf -oL", # force flush - dinamica does not always flush its buffer before crashing
            "%s 2>&1 |", # redirect stderr to stdout
            "sed 's/\\x1b\\[[0-9;]*m//g' |", # strip ansi codes
            "tee '%s';", # write to stdout and file
            "exit ${PIPESTATUS[0]}"
          ),
          paste(shQuote(command), collapse = " "),
          logfile_path
        )
      ),
      error_on_status = FALSE,
      echo = echo,
      spinner = TRUE,
      env = c("current", DINAMICA_HOME = dirname(model_path))
    )
  } else {
    res <- processx::run(
      # If called directly, DinamicaConsole does not flush its buffer upon SIGTERM.
      # stdbuf -oL forces flushing the stdout buffer after every line.
      command = "stdbuf",
      args = c("-oL", command),
      error_on_status = FALSE,
      echo = echo,
      spinner = TRUE,
      env = c("current", DINAMICA_HOME = dirname(model_path))
    )
  }

  if (
    res[["status"]] != 0L ||
      grepl("Dinamica EGO exited with an error", res[["stdout"]])
  ) {
    stop(
      "Dinamica registered an error. \n",
      "Rerun with echo = TRUE or check logfile to see what went wrong."
    )
  }

  invisible(res)
}

# The command that starts DinamicaConsole. With the bundled dynamic loader, Dinamica runs
# against its bundled libraries while the processes around it (bash, sed, tee) and the ones it
# starts (Rscript, g++, python) keep the system's; without it, as in older AppImages,
# DinamicaConsole is taken from the PATH with the bundled libraries on LD_LIBRARY_PATH.
# R's own LD_LIBRARY_PATH is dropped either way: Dinamica's Python finds its libpython next to
# it, and the system directories on R's LD_LIBRARY_PATH would take precedence.
dinamica_console_command <- function() {
  home <- Sys.getenv("DINAMICA_EGO_8_HOME")
  lib_dir <- file.path(home, "usr", "lib")
  loader <- file.path(lib_dir, "ld-linux-x86-64.so.2")
  if (file.exists(loader)) {
    c(
      "env",
      "-u",
      "LD_LIBRARY_PATH",
      loader,
      "--library-path",
      lib_dir,
      file.path(home, "usr", "bin", "DinamicaConsole")
    )
  } else {
    c("env", paste0("LD_LIBRARY_PATH=", lib_dir), "DinamicaConsole")
  }
}

#' @describeIn util_dinamica Set up evoland-specific Dinamica EGO files; execute using
#' `exec_dinamica()`
#' @param work_dir Working dir, where to place ego files and control table
#' @param ... passed to `exec_dinamica()`
#' @noRd
run_alloc_dinamica <- function(
  work_dir = format(Sys.time(), "%Y-%m-%d_%Hh%Mm%Ss"),
  ...
) {
  # Without Dinamica, copy the anterior land use in place of an allocation, so that the
  # plumbing around Dinamica can be tested where it is not installed. Opt in with
  # options(evoland.plus.dinamica_fallback = TRUE); never for real use.
  if (
    isTRUE(getOption("evoland.plus.dinamica_fallback")) && !nzchar(Sys.which("DinamicaConsole"))
  ) {
    warning(
      "DinamicaConsole not found on PATH; ",
      "Copying anterior.tif to posterior.tif as fallback so we can test."
    )
    file.copy(file.path(work_dir, "anterior.tif"), file.path(work_dir, "posterior.tif"))
    return(invisible(NULL))
  }
  # find raw ego files with decoded R/Python code chunks
  decoded_files <-
    list.files(
      path = system.file("dinamica_models", package = "evoland.plus"),
      full.names = TRUE,
      recursive = TRUE
    ) |>
    grep(pattern = "allocation.*\\.ego-decoded$", value = TRUE)

  lapply(decoded_files, function(decoded_file) {
    # Determine relative path and new output path with .ego extension
    base_dir <- system.file("dinamica_models", package = "evoland.plus")
    rel_path <- substring(decoded_file, nchar(base_dir) + 2)
    out_path <- sub("\\.ego-decoded$", ".ego", file.path(work_dir, rel_path))
    ensure_dir(dirname(out_path))
    process_dinamica_script(decoded_file, out_path)
  })

  message("Starting to run model with Dinamica EGO")
  exec_dinamica(
    model_path = file.path(work_dir, "allocation.ego"),
    ...
  )
}

#' @describeIn util_dinamica Encode or decode raw R and Python code chunks in .ego
#' files and their submodels to/from base64
#' @param infile Input file path. Treated as input if passed AsIs using `base::I()`
#' @param outfile Output file path (optional)
#' @param mode Character, either "encode" or "decode"
#' @param check Default TRUE, simple check to ensure that you're handling what you're expecting
#' @noRd
process_dinamica_script <- function(infile, outfile, mode = "encode", check = TRUE) {
  require_suggested("base64enc", "encode and decode Dinamica script chunks")

  mode <- match.arg(mode, c("encode", "decode"))
  if (inherits(infile, "AsIs")) {
    file_text <- unclass(infile)
  } else {
    # read the input file as a single string
    file_text <- readChar(infile, file.info(infile)$size)
  }

  # match the Calculate R or Python Expression blocks - guesswork involved
  pattern <- r'(:= Calculate(?:Python|R)Expression "(\X*?)" (?:\.no )?\{\{)'
  match_positions <- gregexpr(pattern, file_text, perl = TRUE)[[1]]
  if (match_positions[1] == -1) {
    # none found (position -1)
    matches <- character(0)
  } else {
    # extracts first the full match as char vect and then the captured group
    full_matches <- regmatches(file_text, match_positions)
    # Extract the first capture group for each match
    all_matches <- lapply(full_matches, function(m) {
      cap <- regmatches(m, regexec(pattern, m, perl = TRUE))[[1]]
      cap[2]
    })
    matches <- do.call(c, all_matches)
  }

  if (check) {
    non_base64_chars_present <- grepl("[^A-Za-z0-9+=\\n/]", matches)
    if (mode == "encode" && any(!non_base64_chars_present)) {
      stop(
        "There are no non-base64 chars in one of the matched patterns, which seems ",
        "unlikely for an unencoded code chunk. Override this check with ",
        "check = FALSE if you're sure that this is an unencoded file."
      )
    } else if (mode == "decode" && any(non_base64_chars_present)) {
      stop(
        "There are non-base64 chars in one of the matched patterns, which seems ",
        "unlikely for an encoded code chunk. Override this check with ",
        "check = FALSE if you're sure that this is an unencoded file."
      )
    }
  }

  if (length(matches) > 0) {
    encoder_decoder <- if (mode == "encode") {
      function(code) base64enc::base64encode(charToRaw(code))
    } else {
      function(code) rawToChar(base64enc::base64decode(code))
    }
    # matches contains the captured R/python code OR base64-encoded code
    encoded_vec <- vapply(matches, encoder_decoder, character(1), USE.NAMES = FALSE)
    # replace each original code with its base64 encoded version
    for (i in seq_along(encoded_vec)) {
      file_text <- sub(
        pattern = matches[i],
        replacement = encoded_vec[i],
        x = file_text,
        fixed = TRUE
      )
    }
  }

  # Write to outfile if specified, otherwise return the substituted string
  if (!missing(outfile)) {
    writeChar(file_text, outfile, eos = NULL)
    invisible(outfile)
  } else {
    file_text
  }
}
