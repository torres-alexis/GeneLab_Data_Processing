import java.nio.file.Files
import java.nio.file.Path
import java.nio.file.StandardCopyOption
import java.util.regex.Pattern
import nextflow.Global
import nextflow.file.FileHelper
import nextflow.trace.config.TraceConfig

class ProcessingInfo {
    static TraceConfig traceConfig() {
        def trace = new TraceConfig(Global.session.config.trace)
        if (!trace.enabled) return null
        def fields = trace.fields.collect { it.split(':', 2)[0].trim() }
        if (!fields.containsAll(['name', 'status', 'workdir']))
            throw new IllegalArgumentException('Processing records require name, status and workdir in trace.fields')
        if (fields.intersect(['script', 'env']) || !trace.sep || trace.sep.contains('\n') || trace.sep.contains('\r'))
            throw new IllegalArgumentException('Processing records require one trace line per task. Check trace.sep and trace.fields for multiline values.')
        return trace
    }

    private static List taskRecords(TraceConfig trace, def stats) {
        def path = trace.directory
            ? Global.session.outputDir.resolve(trace.directory).resolve(trace.file)
            : FileHelper.asPath(trace.file)
        def separator = Pattern.quote(trace.sep)
        int expected = stats.succeededCount + stats.cachedCount + stats.failedCount

        // Nextflow flushes the trace asynchronously.
        for (int i = 0; i < 100; i++) {
            def text = Files.exists(path) ? Files.readString(path) : ''
            def lines = text.readLines()
            if (text.endsWith('\n') && lines.size() == expected + 1) {
                def header = lines.first().split(separator, -1).toList()
                if (!header.containsAll(['name', 'status', 'workdir']))
                    throw new IllegalStateException("Missing required columns in execution trace: $path")
                return lines.drop(1).collect { line ->
                    def fields = line.split(separator, -1)
                    if (fields.size() != header.size())
                        throw new IllegalStateException("Malformed execution trace: $path")
                    header.withIndex().collectEntries { key, index -> [(key): fields[index]] }
                }
            }
            Thread.sleep(100)
        }
        throw new IllegalStateException("Expected $expected tasks in execution trace: $path")
    }

    static void save(Path results, String suffix, def workflow, TraceConfig trace) {
        def records = taskRecords(trace, workflow.stats)
        def info = results.resolve('processing_info')
        Files.createDirectories(info)
        def command = info.resolve("nextflow_run_command${suffix}.txt")
        def tasks = info.resolve("nextflow_processing_info${suffix}.txt")
        for (target in [command, tasks]) {
            if (target.parent != info || (Files.exists(target) && !Files.isRegularFile(target)))
                throw new IllegalStateException("Invalid processing record destination: $target")
        }
        def staging = Files.createTempDirectory(info, '.nextflow-')
        def commandFile = staging.resolve(command.fileName)
        def taskFile = staging.resolve(tasks.fileName)
        try {
            Files.writeString(commandFile, workflow.commandLine + '\n')
            Files.newBufferedWriter(taskFile).withCloseable { writer ->
                records.each { record ->
                    if (!(record.status in ['COMPLETED', 'CACHED', 'FAILED']))
                        throw new IllegalStateException("Unexpected task status for $record.name: $record.status")
                    def script = record.workdir && record.workdir != '-' ? FileHelper.asPath(record.workdir).resolve('.command.sh') : null
                    writer.write("$record.name\t$record.status\n")
                    if (script && Files.isRegularFile(script) && Files.size(script))
                        writer.write(Files.readString(script))
                    else if (record.status == 'FAILED')
                        writer.write('[shell script unavailable for failed task]\n')
                    else
                        throw new IllegalStateException("Missing task script for $record.name: $script")
                    writer.newLine()
                }
            }
            Files.move(taskFile, tasks, StandardCopyOption.ATOMIC_MOVE, StandardCopyOption.REPLACE_EXISTING)
            Files.move(commandFile, command, StandardCopyOption.ATOMIC_MOVE, StandardCopyOption.REPLACE_EXISTING)
        } finally {
            Files.deleteIfExists(commandFile)
            Files.deleteIfExists(taskFile)
            Files.deleteIfExists(staging)
        }
    }
}
