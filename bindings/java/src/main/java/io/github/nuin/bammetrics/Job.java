package io.github.nuin.bammetrics;

import java.lang.foreign.MemorySegment;
import java.lang.ref.Cleaner;
import java.util.concurrent.atomic.AtomicBoolean;
import java.util.concurrent.locks.ReentrantReadWriteLock;

/**
 * A call running on its own thread in the library. {@link #cancel()} may run on any thread, also during
 * {@link #await()}. {@link #close()} cancels, waits for the calls in flight and frees the native job once; a job
 * never closed is freed by a {@link Cleaner} after it becomes unreachable, which no waiter can be holding.
 */
public final class Job implements AutoCloseable {
    private static final Cleaner CLEANER = Cleaner.create();

    /** What the cleaner holds: the native job and whether it is freed. Never the {@link Job}. */
    private static final class State implements Runnable {
        private final MemorySegment job;
        private final AtomicBoolean freed = new AtomicBoolean();

        State(MemorySegment job) { this.job = job; }

        @Override
        public void run() {
            if (freed.compareAndSet(false, true)) {
                Bammetrics.free(job);
            }
        }
    }

    private final State nativeJob;
    private final Cleaner.Cleanable cleanable;
    private final ReentrantReadWriteLock lock = new ReentrantReadWriteLock();
    private boolean closed;

    Job(MemorySegment job) {
        this.nativeJob = new State(job);
        this.cleanable = CLEANER.register(this, nativeJob);
    }

    /** Blocks until the call ends; a second call returns the same reply. */
    public Reply await() {
        lock.readLock().lock();
        try {
            if (closed) throw new IllegalStateException("job closed");
            return Bammetrics.waitFor(nativeJob.job);
        } finally {
            lock.readLock().unlock();
        }
    }

    /** Asks the call to stop; one that already finished keeps its reply. A closed job ignores it. */
    public void cancel() {
        lock.readLock().lock();
        try {
            if (!closed) Bammetrics.cancel(nativeJob.job);
        } finally {
            lock.readLock().unlock();
        }
    }

    /** Cancels, waits for every {@link #await()} in flight, then frees the job. A second close does nothing. */
    @Override
    public void close() {
        cancel();
        lock.writeLock().lock();
        try {
            if (closed) return;
            closed = true;
            cleanable.clean();
        } finally {
            lock.writeLock().unlock();
        }
    }
}
