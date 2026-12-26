package io.github.nuin.bammetrics;

import java.lang.foreign.MemorySegment;
import java.lang.ref.Cleaner;
import java.lang.ref.Reference;
import java.util.concurrent.atomic.AtomicBoolean;
import java.util.concurrent.locks.ReentrantReadWriteLock;

/**
 * A call running on its own thread in the library. {@link #cancel()} may run on any thread, also during
 * {@link #await()}. {@link #close()} cancels, waits for the calls in flight and frees the native job once; a job
 * never closed is freed by a {@link Cleaner} after it becomes unreachable, on a daemon thread of its own:
 * {@code bm_job_free} cancels and joins a call still running, which must not block the cleaner's thread.
 * {@link #await()} and {@link #cancel()}
 * end with {@link Reference#reachabilityFence(Object)} on the job, so it stays reachable until the native call
 * returns, also when the caller drops its last reference during the call.
 */
public final class Job implements AutoCloseable {
    private static final Cleaner CLEANER = Cleaner.create();

    /** What the cleaner holds: the native job and whether it is freed. Never the {@link Job}. */
    private static final class State implements Runnable {
        private final MemorySegment job;
        private final AtomicBoolean freed = new AtomicBoolean();

        State(MemorySegment job) { this.job = job; }

        /** Frees the job on this thread, once: {@link Job#close()}, which waits by contract. */
        void freeHere() {
            if (freed.compareAndSet(false, true)) {
                Bammetrics.free(job);
            }
        }

        /** The cleaner's action: the free, which may join a running call, on a daemon thread. */
        @Override
        public void run() {
            if (freed.compareAndSet(false, true)) {
                Thread.ofPlatform()
                        .name("bammetrics-job-free")
                        .daemon(true)
                        .start(() -> Bammetrics.free(job));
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
            Reference.reachabilityFence(this);
        }
    }

    /** Asks the call to stop; one that already finished keeps its reply. A closed job ignores it. */
    public void cancel() {
        lock.readLock().lock();
        try {
            if (!closed) Bammetrics.cancel(nativeJob.job);
        } finally {
            lock.readLock().unlock();
            Reference.reachabilityFence(this);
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
            nativeJob.freeHere();
            cleanable.clean();
        } finally {
            lock.writeLock().unlock();
        }
    }
}
