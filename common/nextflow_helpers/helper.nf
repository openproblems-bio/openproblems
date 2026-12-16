Map findArgumentSchema(Map config, String argument_id) {
  def argument_groups =
    (config.argument_groups ?: []) +
    [
      arguments: config.arguments ?: []
    ]

  def schema_value = argument_groups.findResult{ gr ->
    gr.arguments.find { arg ->
      arg.name == ("--" + argument_id)
    }
  }
  return schema_value
}

Boolean checkItemAllowed(String item, List include, List exclude, String includeArgName, String excludeArgName) {

  // Throw an error if both include and exclude lists are provided
  if (include != null && exclude != null) {
      throw new Exception("Cannot define both ${includeArgName} and ${excludeArgName}")
  }

  if (include) {
    return include.contains(item)
  }
  if (exclude) {
    return !exclude.contains(item)
  }

  return true
}

// helper functions for running parameterised methods.
//
// a parameterised method is a method component that is run once per named
// parameter set ("paramset"). the paramsets are defined in the method
// component's `info.variants`, or overridden with the workflow's `--paramsets`
// file. each run is tagged with `paramset_name` and `paramset` in the state,
// which end up in the score output (null for non-parameterised methods).

// collect the default paramsets from the method configs' info.variants
Map paramsetsFromVariants(List methods) {
  methods.collectEntries { method ->
    [method.config.name, method.config.info.variants ?: [:]]
  }.findAll { it.value }
}

// expand one (id, state) tuple into one copy per (method, paramset) pair,
// plus one untagged copy for the methods without paramsets
List expandParamsets(String id, Map state, Map methodParamsets) {
  def parameterisedMethods = methodParamsets.keySet() as List
  def untagged = [
    [id, state + [paramset_method: null, paramset_name: null, paramset: null, parameterised_methods: parameterisedMethods]]
  ]
  def tagged = methodParamsets.collectMany { methodName, paramsets ->
    paramsets.collect { psName, psArgs ->
      [id, state + [paramset_method: methodName, paramset_name: psName, paramset: psArgs ?: [:], parameterised_methods: parameterisedMethods]]
    }
  }
  untagged + tagged
}

// a paramset-tagged state only runs its own method; the untagged state only
// runs the methods without paramsets
Boolean methodMatchesParamset(Map state, String compName) {
  state.paramset_method
    ? compName == state.paramset_method
    : !state.parameterised_methods.contains(compName)
}

// check a (method, paramset) pair against --methods_include/--methods_exclude.
// both the plain component name and "<name>.<paramset_name>" are matched, so a
// run can include or exclude either a whole method or a single paramset.
Boolean checkMethodAllowed(String compName, String paramsetName, List include, List exclude) {
  def names = [compName]
  if (paramsetName) {
    names += compName + "." + paramsetName
  }
  if (include != null && exclude != null) {
    throw new Exception("Cannot define both methods_include and methods_exclude")
  }
  if (include) {
    return names.any { include.contains(it) }
  }
  if (exclude) {
    return !names.any { exclude.contains(it) }
  }
  return true
}

// --- resources of a task ------------------------------------------------------
// Nextflow writes the resources a task used to `.command.trace` in its work
// directory, if the trace is enabled. the work directory is found from a file
// the task created, so this also works for a task that was cached.

// read the resources used by the task that created `path`, in the quantities
// and units of the `run_*` fields in the results. null if there is no trace.
Map readTaskResources(Path path) {
  def dir = path.parent
  while (dir != null && !dir.resolve(".command.run").exists()) {
    dir = dir.parent
  }
  readWorkDirResources(dir)
}

// read the resources used by the task that ran in work directory `dir`
Map readWorkDirResources(Path dir) {
  def trace_file = dir?.resolve(".command.trace")
  if (trace_file == null || !trace_file.exists()) {
    return null
  }
  def trace = trace_file.readLines()
    .findAll { it.contains("=") }
    .collectEntries { it.split("=", 2) as List }
  // a task that stopped early, e.g. because it failed, may have no measurements
  if (!trace.realtime) {
    return null
  }
  def scaled = { String field, double divisor ->
    trace[field] ? (trace[field] as double) / divisor : null
  }
  [
    duration_secs: scaled("realtime", 1000),
    cpu_pct: scaled("%cpu", 10),
    peak_memory_mb: scaled("peak_vmem", 1024),
    disk_read_mb: scaled("rchar", 1024 * 1024),
    disk_write_mb: scaled("wchar", 1024 * 1024),
    // run times can only be compared between runs on the same kind of cpu
    cpu_model: trace.cpu_model
  ]
}

// --- tasks that failed -----------------------------------------------------------
// a task that failed gives no output, so the workflow cannot find its work
// directory the way readTaskResources() does. Nextflow does list every task in
// its trace file, also the ones that failed or were cached, and adds each task
// right after it finished. so at the end of the workflow, the trace file tells
// how every task ended and where it ran. a task is found by its tag, which is
// the id of the run it belongs to.

// every attempt at the tasks tagged with one of `tags`, in the order they
// finished, by tag. waits up to `timeout_secs` for the last tasks to be listed.
// empty if the trace is not enabled or cannot be read: what is recorded about
// failures must never stop the results from being published.
Map<String, List<Map>> readTaskAttempts(Collection<String> tags, int timeout_secs = 30) {
  try {
    def trace_config = workflow.session.config.trace ?: [:]
    if (!trace_config.enabled || !trace_config.file) {
      return [:]
    }
    def trace_file = file(trace_config.file)
    def deadline = System.currentTimeMillis() + timeout_secs * 1000
    def attempts = readTraceFile(trace_file)
    while (!attempts.keySet().containsAll(tags) && System.currentTimeMillis() < deadline) {
      sleep(1000)
      attempts = readTraceFile(trace_file)
    }
    attempts
      .findAll { tag, rows -> tag in tags }
      .collectEntries { tag, rows -> [tag, rows.collect { describeAttempt(it) }] }
  } catch (Exception e) {
    log.warn "Could not read how the tasks ended from the trace file: ${e.message}"
    [:]
  }
}

// the rows of a trace file, by the tag in the name of their task: `<process> (<tag>)`
Map<String, List<Map>> readTraceFile(Path trace_file) {
  if (!trace_file.exists()) {
    return [:]
  }
  def lines = trace_file.readLines()
  if (lines.size() < 2) {
    return [:]
  }
  def header = lines[0].split("\t") as List
  lines.drop(1)
    .collect { line -> [header, line.split("\t", -1) as List].transpose().collectEntries() }
    .findAll { row -> row.name?.endsWith(")") && row.name.contains(" (") }
    .groupBy { row -> row.name.substring(row.name.indexOf(" (") + 2, row.name.length() - 1) }
}

// how one attempt at a task ended, from its row in the trace file and its work directory
Map describeAttempt(Map row) {
  def dir = row.workdir ? file(row.workdir) : findWorkDir(row.hash)
  def failed = row.status == "FAILED"
  [
    status: row.status,
    exit_code: row.exit?.isInteger() ? row.exit as int : null,
    resources: readWorkDirResources(dir),
    error: failed ? readTaskError(dir) : null,
    work_dir: dir?.toUriString()
  ].findAll { key, value -> value != null }
}

// the work directory of a task, from the short hash in the trace file (`ab/cdef12`)
Path findWorkDir(String hash) {
  if (!hash?.contains("/")) {
    return null
  }
  def (prefix, start) = hash.tokenize("/")
  workflow.workDir.resolve(prefix).listFiles()?.find { it.name.startsWith(start) }
}

// the last lines a task wrote to stderr, which usually say what went wrong
String readTaskError(Path dir, int num_lines = 20) {
  def err_file = dir?.resolve(".command.err")
  if (err_file == null || !err_file.exists()) {
    return null
  }
  err_file.readLines().takeRight(num_lines).join("\n").trim() ?: null
}

// --- files in LaminDB -----------------------------------------------------------
// with the nf-lamin plugin, an input can be given as a `lamin://` uri. such a
// uri holds the uid of the artifact, so it tells which version of a file was used.

// the uri of a file in LaminDB (`lamin://<instance>/artifact/<uid>`), null for
// a file that comes from elsewhere
String laminUri(path) {
  def uri = path instanceof Path ? path.toUriString() : path?.toString()
  uri?.startsWith("lamin://") ? uri : null
}
