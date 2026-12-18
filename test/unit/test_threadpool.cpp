#include <gtest/gtest.h>

#include <atomic>
#include <chrono>
#include <condition_variable>
#include <future>
#include <memory>
#include <mutex>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <thread>
#include <vector>

#include "workflow/threadpool.h"

namespace
{

// Every wait in this file is bounded so a misbehaving pool fails the test
// instead of hanging the binary. Generous enough that a loaded CI box will not
// trip it, short enough that a real deadlock is reported rather than timing out
// the whole job.
constexpr auto kWaitLimit = std::chrono::seconds(20);

/// A one-shot gate used to hold a worker inside a task deterministically,
/// without sleeping. wait() returns false if the gate was never opened, so a
/// test can report a failure instead of blocking forever.
class Gate
{
public:
    void open()
    {
        {
            std::lock_guard<std::mutex> lock(_mutex);
            _open = true;
        }
        _cv.notify_all();
    }

    bool wait()
    {
        std::unique_lock<std::mutex> lock(_mutex);
        return _cv.wait_for(lock, kWaitLimit, [this] { return _open; });
    }

private:
    std::mutex _mutex;
    std::condition_variable _cv;
    bool _open = false;
};

/// Counter that can be waited on with a bounded timeout.
class Counter
{
public:
    void bump()
    {
        {
            std::lock_guard<std::mutex> lock(_mutex);
            _count++;
        }
        _cv.notify_all();
    }

    int value()
    {
        std::lock_guard<std::mutex> lock(_mutex);
        return _count;
    }

    bool wait_for_at_least(int target)
    {
        std::unique_lock<std::mutex> lock(_mutex);
        return _cv.wait_for(lock, kWaitLimit, [this, target] { return _count >= target; });
    }

private:
    std::mutex _mutex;
    std::condition_variable _cv;
    int _count = 0;
};

int doubler(int value)
{
    return value * 2;
}

// ----------------------------------------------------------------------------
// Results and argument forwarding
// ----------------------------------------------------------------------------

TEST(ThreadPool, ReturnsTaskResultThroughFuture)
{
    ThreadPool pool(2);

    std::future<int> result = pool.enqueue([] { return 42; });

    ASSERT_EQ(result.wait_for(kWaitLimit), std::future_status::ready);
    EXPECT_EQ(result.get(), 42);
}

TEST(ThreadPool, ForwardsBoundArgumentsToTheTask)
{
    ThreadPool pool(2);

    std::future<std::string> joined = pool.enqueue(
        [](const std::string& prefix, int number) { return prefix + std::to_string(number); },
        std::string("detector-"),
        3);
    std::future<int> doubled = pool.enqueue(&doubler, 21);

    ASSERT_EQ(joined.wait_for(kWaitLimit), std::future_status::ready);
    ASSERT_EQ(doubled.wait_for(kWaitLimit), std::future_status::ready);
    EXPECT_EQ(joined.get(), "detector-3");
    EXPECT_EQ(doubled.get(), 42);
}

TEST(ThreadPool, SupportsVoidReturningTasks)
{
    ThreadPool pool(1);
    std::atomic<int> side_effect{0};

    std::future<void> done = pool.enqueue([&side_effect] { side_effect.store(7); });

    ASSERT_EQ(done.wait_for(kWaitLimit), std::future_status::ready);
    done.get();
    EXPECT_EQ(side_effect.load(), 7);
}

TEST(ThreadPool, SupportsMoveOnlyResultTypes)
{
    ThreadPool pool(1);

    std::future<std::unique_ptr<int> > result =
        pool.enqueue([] { return std::make_unique<int>(99); });

    ASSERT_EQ(result.wait_for(kWaitLimit), std::future_status::ready);
    std::unique_ptr<int> value = result.get();
    ASSERT_NE(value, nullptr);
    EXPECT_EQ(*value, 99);
}

TEST(ThreadPool, PassesArgumentsByReferenceWithStdRef)
{
    // enqueue() binds its arguments, so a reference parameter only stays a
    // reference when the caller wraps it in std::ref.
    ThreadPool pool(1);
    int target = 1;

    std::future<void> done = pool.enqueue([](int& value) { value = 5; }, std::ref(target));

    ASSERT_EQ(done.wait_for(kWaitLimit), std::future_status::ready);
    done.get();
    EXPECT_EQ(target, 5);
}

// ----------------------------------------------------------------------------
// Scheduling guarantees
// ----------------------------------------------------------------------------

TEST(ThreadPool, RunsEveryTaskExactlyOnce)
{
    constexpr int kTasks = 200;
    ThreadPool pool(4);

    std::vector<std::atomic<int> > run_count(kTasks);
    for (int i = 0; i < kTasks; i++)
    {
        run_count[i].store(0);
    }

    std::vector<std::future<int> > results;
    results.reserve(kTasks);
    for (int i = 0; i < kTasks; i++)
    {
        results.push_back(pool.enqueue(
            [&run_count](int index)
            {
                run_count[index].fetch_add(1);
                return index;
            },
            i));
    }

    long long sum = 0;
    for (int i = 0; i < kTasks; i++)
    {
        ASSERT_EQ(results[i].wait_for(kWaitLimit), std::future_status::ready) << "task " << i;
        sum += results[i].get();
    }

    EXPECT_EQ(sum, (static_cast<long long>(kTasks) * (kTasks - 1)) / 2);
    for (int i = 0; i < kTasks; i++)
    {
        EXPECT_EQ(run_count[i].load(), 1) << "task " << i << " did not run exactly once";
    }
}

TEST(ThreadPool, SingleWorkerRunsTasksInEnqueueOrder)
{
    ThreadPool pool(1);
    std::mutex mutex;
    std::vector<int> order;
    std::vector<std::future<void> > done;

    constexpr int kTasks = 50;
    for (int i = 0; i < kTasks; i++)
    {
        done.push_back(pool.enqueue(
            [&mutex, &order](int index)
            {
                std::lock_guard<std::mutex> lock(mutex);
                order.push_back(index);
            },
            i));
    }

    for (int i = 0; i < kTasks; i++)
    {
        ASSERT_EQ(done[i].wait_for(kWaitLimit), std::future_status::ready) << "task " << i;
        done[i].get();
    }

    std::vector<int> expected(kTasks);
    std::iota(expected.begin(), expected.end(), 0);
    EXPECT_EQ(order, expected);
}

TEST(ThreadPool, RunsTasksOnWorkerThreadsNotOnTheCaller)
{
    ThreadPool pool(1);
    const std::thread::id caller = std::this_thread::get_id();

    std::future<std::thread::id> where = pool.enqueue([] { return std::this_thread::get_id(); });

    ASSERT_EQ(where.wait_for(kWaitLimit), std::future_status::ready);
    EXPECT_NE(where.get(), caller);
}

TEST(ThreadPool, RunsAsManyTasksConcurrentlyAsItHasWorkers)
{
    // Each task only finishes once every other task has also started, so the
    // test can only pass if all four workers really run in parallel. The wait
    // inside each task is bounded, so a serialising pool fails instead of
    // deadlocking.
    constexpr int kWorkers = 4;
    ThreadPool pool(kWorkers);
    Counter started;

    std::vector<std::future<bool> > results;
    results.reserve(kWorkers);
    for (int i = 0; i < kWorkers; i++)
    {
        results.push_back(pool.enqueue(
            [&started]
            {
                started.bump();
                return started.wait_for_at_least(kWorkers);
            }));
    }

    for (int i = 0; i < kWorkers; i++)
    {
        ASSERT_EQ(results[i].wait_for(kWaitLimit), std::future_status::ready) << "task " << i;
        EXPECT_TRUE(results[i].get()) << "task " << i << " never saw all workers running";
    }
}

TEST(ThreadPool, AcceptsEnqueuesFromManyThreadsAtOnce)
{
    constexpr int kProducers = 8;
    constexpr int kPerProducer = 50;
    ThreadPool pool(4);
    std::atomic<int> ran{0};

    std::mutex mutex;
    std::vector<std::future<void> > results;
    std::vector<std::thread> producers;
    producers.reserve(kProducers);
    for (int p = 0; p < kProducers; p++)
    {
        producers.emplace_back(
            [&]
            {
                for (int i = 0; i < kPerProducer; i++)
                {
                    std::future<void> f = pool.enqueue([&ran] { ran.fetch_add(1); });
                    std::lock_guard<std::mutex> lock(mutex);
                    results.push_back(std::move(f));
                }
            });
    }
    for (std::thread& producer : producers)
    {
        producer.join();
    }

    ASSERT_EQ(results.size(), static_cast<size_t>(kProducers * kPerProducer));
    for (size_t i = 0; i < results.size(); i++)
    {
        ASSERT_EQ(results[i].wait_for(kWaitLimit), std::future_status::ready) << "task " << i;
        results[i].get();
    }
    EXPECT_EQ(ran.load(), kProducers * kPerProducer);
}

TEST(ThreadPool, UsesEveryWorkerThreadOverManyTasks)
{
    constexpr int kWorkers = 3;
    ThreadPool pool(kWorkers);
    Counter started;

    // Hold every worker at once so each of them is forced to report its id.
    std::vector<std::future<std::thread::id> > results;
    results.reserve(kWorkers);
    for (int i = 0; i < kWorkers; i++)
    {
        results.push_back(pool.enqueue(
            [&started]
            {
                started.bump();
                started.wait_for_at_least(kWorkers);
                return std::this_thread::get_id();
            }));
    }

    std::set<std::thread::id> ids;
    for (int i = 0; i < kWorkers; i++)
    {
        ASSERT_EQ(results[i].wait_for(kWaitLimit), std::future_status::ready) << "task " << i;
        ids.insert(results[i].get());
    }
    EXPECT_EQ(ids.size(), static_cast<size_t>(kWorkers));
}

// ----------------------------------------------------------------------------
// Error handling
// ----------------------------------------------------------------------------

TEST(ThreadPool, PropagatesTaskExceptionThroughTheFuture)
{
    ThreadPool pool(2);

    std::future<int> result = pool.enqueue([]() -> int { throw std::runtime_error("boom"); });

    ASSERT_EQ(result.wait_for(kWaitLimit), std::future_status::ready);
    try
    {
        const int value = result.get();
        FAIL() << "expected the task exception to be rethrown by future::get(), got " << value;
    }
    catch (const std::runtime_error& e)
    {
        EXPECT_STREQ(e.what(), "boom");
    }
}

TEST(ThreadPool, PropagatesNonStandardExceptionsThroughTheFuture)
{
    ThreadPool pool(1);

    std::future<void> result = pool.enqueue([] { throw 17; });

    ASSERT_EQ(result.wait_for(kWaitLimit), std::future_status::ready);
    EXPECT_THROW(result.get(), int);
}

TEST(ThreadPool, WorkerSurvivesAThrowingTask)
{
    // packaged_task captures the exception, so the worker loop must keep
    // running and later tasks must still be serviced.
    ThreadPool pool(1);

    std::future<void> thrower = pool.enqueue([] { throw std::runtime_error("boom"); });
    std::future<int> after_first = pool.enqueue([] { return 1; });
    std::future<int> after_second = pool.enqueue([] { return 2; });

    ASSERT_EQ(thrower.wait_for(kWaitLimit), std::future_status::ready);
    EXPECT_THROW(thrower.get(), std::runtime_error);

    ASSERT_EQ(after_first.wait_for(kWaitLimit), std::future_status::ready);
    ASSERT_EQ(after_second.wait_for(kWaitLimit), std::future_status::ready);
    EXPECT_EQ(after_first.get(), 1);
    EXPECT_EQ(after_second.get(), 2);
}

// ----------------------------------------------------------------------------
// Destruction
// ----------------------------------------------------------------------------

TEST(ThreadPool, DestructorRunsWorkThatWasStillQueued)
{
    constexpr int kQueued = 10;
    Counter counter;
    Gate gate;

    {
        ThreadPool pool(1);

        // The single worker parks inside this task, so everything enqueued
        // after it is still sitting in the queue when the pool is destroyed.
        pool.enqueue(
            [&gate, &counter]
            {
                EXPECT_TRUE(gate.wait()) << "gate was never opened";
                counter.bump();
            });
        for (int i = 0; i < kQueued; i++)
        {
            pool.enqueue([&counter] { counter.bump(); });
        }

        EXPECT_EQ(counter.value(), 0) << "work ran while the only worker was blocked";
        gate.open();
    }

    EXPECT_EQ(counter.value(), kQueued + 1);
}

TEST(ThreadPool, DestructorJoinsWorkersSoNoTaskOutlivesThePool)
{
    constexpr int kTasks = 64;
    std::atomic<int> ran{0};

    {
        ThreadPool pool(4);
        for (int i = 0; i < kTasks; i++)
        {
            pool.enqueue([&ran] { ran.fetch_add(1); });
        }
    }

    // If the destructor did not join, this read could race with a live worker.
    EXPECT_EQ(ran.load(), kTasks);
}

TEST(ThreadPool, ZeroWorkerPoolDestructsWithoutHangingAndBreaksPendingFutures)
{
    std::atomic<int> ran{0};
    std::future<int> orphan;

    {
        ThreadPool pool(0);
        orphan = pool.enqueue(
            [&ran]
            {
                ran.fetch_add(1);
                return 1;
            });
        EXPECT_EQ(ran.load(), 0);
    }

    // No worker ever popped the task; destroying the queue abandons the
    // packaged_task, which makes the future ready with a broken promise.
    EXPECT_EQ(ran.load(), 0);
    ASSERT_TRUE(orphan.valid());
    ASSERT_EQ(orphan.wait_for(kWaitLimit), std::future_status::ready);
    try
    {
        const int value = orphan.get();
        FAIL() << "expected a broken promise from a task that never ran, got " << value;
    }
    catch (const std::future_error& e)
    {
        EXPECT_EQ(e.code(), std::make_error_code(std::future_errc::broken_promise));
    }
}

TEST(ThreadPool, EmptyPoolDestructsCleanlyWithNoWorkAtAll)
{
    EXPECT_NO_THROW({ ThreadPool pool(0); });
    EXPECT_NO_THROW({ ThreadPool pool(4); });
}

TEST(ThreadPool, TaskMayEnqueueMoreWorkIntoThePool)
{
    // The fitting pipeline fans work out from inside tasks, so re-entrant
    // enqueue has to work. Two workers means the inner task has somewhere to
    // run while the outer one waits for it.
    ThreadPool pool(2);

    std::future<int> outer = pool.enqueue(
        [&pool]
        {
            std::future<int> inner = pool.enqueue([] { return 20; });
            if (inner.wait_for(kWaitLimit) != std::future_status::ready)
            {
                return -1;
            }
            return inner.get() + 1;
        });

    ASSERT_EQ(outer.wait_for(kWaitLimit), std::future_status::ready);
    EXPECT_EQ(outer.get(), 21);
}

// ----------------------------------------------------------------------------
// Documented gap
// ----------------------------------------------------------------------------

// ThreadPool::enqueue() throws std::runtime_error("enqueue on stopped
// ThreadPool") when `stop` is set, but `stop` is only ever set by the
// destructor. There is no public way to stop a pool and keep using it, so that
// branch is unreachable from a well-formed program: calling enqueue() on a
// destroyed pool is undefined behaviour, not a testable error path.
TEST(ThreadPool, DISABLED_EnqueueAfterStopThrows)
{
    FAIL() << "unreachable: ThreadPool has no public stop(); `stop` is set only in ~ThreadPool";
}

} // namespace
