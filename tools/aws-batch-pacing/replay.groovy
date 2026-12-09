import nextflow.Session
import nextflow.executor.ExecutorConfig
import nextflow.cloud.aws.batch.AwsBatchExecutor
import nextflow.util.ThrottlingExecutor

def config = new File(args[0]).readLines()
def setting = { key ->
    def row = config.find { it.startsWith(key + ' = ') }
    assert row : "Missing configuration: ${key}"
    row.split(' = ', 2)[1].replace("'", '')
}
def executor = new AwsBatchExecutor()
executor.session = new Session([aws: [batch: [submitMaxRate:setting('aws.batch.submitMaxRate'), submitErrorBurstDelay:setting('aws.batch.submitErrorBurstDelay')]]])
executor.config = new ExecutorConfig([submitRateLimit:setting('executor.submitRateLimit')])
def factory = AwsBatchExecutor.getDeclaredMethod('createExecutorService', String)
factory.accessible = true
def submission = factory.invoke(executor, 'AWSBatch-executor')
def cancellation = factory.invoke(executor, 'AWSBatch-reaper')
def optionsField = ThrottlingExecutor.getDeclaredField('opts')
optionsField.accessible = true
def opts = optionsField.get(submission)
def reaper = optionsField.get(cancellation)
assert reaper.limiter.rate == 50 && reaper.errorBurstDelay.millis == 1000
assert opts.limiter.rate == 25 && opts.rampUpMaxRate == 25 && opts.errorBurstDelay.millis == 15000
try {
    submission.slowDown0()
    assert opts.limiter.rate == 12.5
    12.times {
        Thread.sleep(1000)
        submission.slowDown0()
        assert opts.limiter.rate == 12.5
    }
    println 'Twelve seconds of repeated errors: 25 -> 12.5 submissions/sec'
    Thread.sleep(3200)
    submission.slowDown0()
    assert opts.limiter.rate == 6.25
    println 'Continuing errors after 15 seconds: 12.5 -> 6.25'
    20.times { submission.speedUp0(opts.limiter) }
    assert opts.limiter.rate == 25
    println 'Repeated recovery increments stop at 25'
} finally {
    submission.shutdownNow()
    cancellation.shutdownNow()
}
