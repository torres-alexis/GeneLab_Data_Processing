import java.nio.file.Files
import java.nio.file.Path
import java.nio.file.StandardCopyOption
import nextflow.cache.CacheFactory

class ProcessingInfo {
    private static void writeScripts(Path file, def workflow) {
        def cache = CacheFactory.create(workflow.sessionId, workflow.runName)
        def seen = new HashSet()
        int count = 0
        cache.openForRead().withCloseable { db ->
            Files.newBufferedWriter(file).withCloseable { writer ->
                db.eachRecord { key, record ->
                    count++
                    if (seen.add(key)) {
                        writer.write(record.getFmtStr('name') + '\t' + record.getFmtStr('script'))
                        writer.newLine()
                    }
                }
            }
        }
        def stats = workflow.stats
        int expected = stats.succeededCount + stats.cachedCount + stats.failedCount
        if (count != expected)
            throw new IllegalStateException("Expected $expected task records for $workflow.runName, found $count")
    }

    static void save(Path results, String suffix, def workflow) {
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
            writeScripts(taskFile, workflow)
            Files.move(taskFile, tasks, StandardCopyOption.ATOMIC_MOVE, StandardCopyOption.REPLACE_EXISTING)
            Files.move(commandFile, command, StandardCopyOption.ATOMIC_MOVE, StandardCopyOption.REPLACE_EXISTING)
        } finally {
            Files.deleteIfExists(commandFile)
            Files.deleteIfExists(taskFile)
            Files.deleteIfExists(staging)
        }
    }
}
