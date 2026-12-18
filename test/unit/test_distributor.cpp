#include <gtest/gtest.h>

#include <atomic>
#include <chrono>
#include <condition_variable>
#include <functional>
#include <future>
#include <memory>
#include <mutex>
#include <numeric>
#include <queue>
#include <stdexcept>
#include <string>
#include <thread>
#include <type_traits>
#include <vector>

#include "workflow/distributor.h"
#include "workflow/pipeline.h"
#include "workflow/sink.h"
#include "workflow/source.h"

namespace
{

// Sink::wait_and_stop() polls on a 400 ms timer, so anything that waits on a
// live sink needs headroom. Every wait below is bounded so a stuck pipeline
// fails the test rather than hanging the binary.
constexpr auto kWaitLimit = std::chrono::seconds(20);

using workflow::Distributor;
using workflow::Sink;
using workflow::Source;

/// Thread-safe recorder for values that arrive on a sink worker thread.
template<typename T>
class Collector
{
public:
    void add(T value)
    {
        {
            std::lock_guard<std::mutex> lock(_mutex);
            _values.push_back(std::move(value));
        }
        _cv.notify_all();
    }

    std::vector<T> values()
    {
        std::lock_guard<std::mutex> lock(_mutex);
        return _values;
    }

    size_t size()
    {
        std::lock_guard<std::mutex> lock(_mutex);
        return _values.size();
    }

    bool wait_for_size(size_t target)
    {
        std::unique_lock<std::mutex> lock(_mutex);
        return _cv.wait_for(lock, kWaitLimit, [this, target] { return _values.size() >= target; });
    }

    std::function<void (T)> callback()
    {
        return [this](T value) { this->add(std::move(value)); };
    }

private:
    std::mutex _mutex;
    std::condition_variable _cv;
    std::vector<T> _values;
};

/// Source is abstract (run() is pure virtual); this is the minimal concrete
/// source used to exercise connect() without touching any file or socket.
template<typename T>
class Test_Source : public Source<T>
{
public:
    void run() override { /* driven explicitly by emit() in the tests */ }

    void emit(T value) { this->_output_callback_func(std::move(value)); }

    bool has_output_callback() const { return static_cast<bool>(this->_output_callback_func); }
};

std::vector<int> drain(std::queue<std::future<int> >& queue)
{
    std::vector<int> out;
    while (!queue.empty())
    {
        out.push_back(queue.front().get());
        queue.pop();
    }
    return out;
}

// ----------------------------------------------------------------------------
// Distributor
// ----------------------------------------------------------------------------

TEST(Distributor, QueueStartsEmpty)
{
    Distributor<int, int> distributor(2);
    EXPECT_TRUE(distributor.is_queue_empty());
}

TEST(Distributor, AppliesTheConfiguredFunctionToEachInput)
{
    Distributor<int, int> distributor(2);
    distributor.set_function([](int value) { return value * 3; });

    distributor.distribute(7);

    EXPECT_FALSE(distributor.is_queue_empty());
    EXPECT_EQ(distributor.front_pop(), 21);
    EXPECT_TRUE(distributor.is_queue_empty());
}

TEST(Distributor, FrontPopReturnsResultsInDistributeOrder)
{
    // Four workers may finish out of order, but the futures are queued in
    // distribute() order, so results must come back in input order.
    constexpr int kCount = 32;
    Distributor<int, int> distributor(4);
    distributor.set_function([](int value) { return value * value; });

    for (int i = 0; i < kCount; i++)
    {
        distributor.distribute(i);
    }

    for (int i = 0; i < kCount; i++)
    {
        EXPECT_EQ(distributor.front_pop(), i * i) << "at index " << i;
    }
    EXPECT_TRUE(distributor.is_queue_empty());
}

TEST(Distributor, FrontChunkMovesEveryPendingFutureOut)
{
    constexpr int kCount = 16;
    Distributor<int, int> distributor(3);
    distributor.set_function([](int value) { return value + 100; });

    for (int i = 0; i < kCount; i++)
    {
        distributor.distribute(i);
    }

    std::queue<std::future<int> > chunk;
    distributor.front_chunk(&chunk);

    EXPECT_TRUE(distributor.is_queue_empty());
    ASSERT_EQ(chunk.size(), static_cast<size_t>(kCount));

    std::vector<int> expected(kCount);
    std::iota(expected.begin(), expected.end(), 100);
    EXPECT_EQ(drain(chunk), expected);
}

TEST(Distributor, FrontChunkAppendsToTheTargetInsteadOfReplacingIt)
{
    Distributor<int, int> distributor(1);
    distributor.set_function([](int value) { return value; });

    std::promise<int> seeded;
    seeded.set_value(-1);
    std::queue<std::future<int> > chunk;
    chunk.push(seeded.get_future());

    distributor.distribute(1);
    distributor.distribute(2);
    distributor.front_chunk(&chunk);

    ASSERT_EQ(chunk.size(), 3u);
    EXPECT_EQ(drain(chunk), (std::vector<int>{-1, 1, 2}));
}

TEST(Distributor, FrontChunkOnAnEmptyQueueIsANoOp)
{
    Distributor<int, int> distributor(1);
    distributor.set_function([](int value) { return value; });

    std::queue<std::future<int> > chunk;
    distributor.front_chunk(&chunk);

    EXPECT_TRUE(chunk.empty());
    EXPECT_TRUE(distributor.is_queue_empty());
}

TEST(Distributor, CallbackFuncFeedsDistribute)
{
    Distributor<int, int> distributor(2);
    distributor.set_function([](int value) { return value - 1; });

    std::function<void (int)> callback = distributor.get_callback_func();
    ASSERT_TRUE(static_cast<bool>(callback));
    callback(10);
    callback(20);

    EXPECT_EQ(distributor.front_pop(), 9);
    EXPECT_EQ(distributor.front_pop(), 19);
}

TEST(Distributor, TransformsBetweenDifferentInputAndOutputTypes)
{
    Distributor<int, std::string> distributor(2);
    distributor.set_function([](int value) { return "v" + std::to_string(value); });

    distributor.distribute(5);

    EXPECT_EQ(distributor.front_pop(), "v5");
}

TEST(Distributor, CarriesSharedPointerPayloads)
{
    // This is the shape the real pipeline uses: Stream_Block_Ptr in, same
    // pointer out after fitting.
    using Payload = std::shared_ptr<int>;
    Distributor<Payload, Payload> distributor(2);
    distributor.set_function(
        [](Payload block)
        {
            (*block)++;
            return block;
        });

    Payload block = std::make_shared<int>(1);
    distributor.distribute(block);

    Payload out = distributor.front_pop();
    EXPECT_EQ(out, block) << "the distributor must forward the same shared block";
    EXPECT_EQ(*block, 2);
}

TEST(Distributor, StoresTaskExceptionsInTheFutureAndRethrowsFromFrontPop)
{
    Distributor<int, int> distributor(2);
    distributor.set_function(
        [](int value) -> int
        {
            if (value == 2)
            {
                throw std::runtime_error("bad block");
            }
            return value;
        });

    distributor.distribute(1);
    distributor.distribute(2);
    distributor.distribute(3);

    EXPECT_EQ(distributor.front_pop(), 1);
    EXPECT_THROW(distributor.front_pop(), std::runtime_error);
    // A failed job must not strand the jobs queued behind it.
    EXPECT_EQ(distributor.front_pop(), 3);
    EXPECT_TRUE(distributor.is_queue_empty());
}

TEST(Distributor, DistributingWithNoFunctionSetFailsInTheFutureNotTheCaller)
{
    Distributor<int, int> distributor(1);

    EXPECT_NO_THROW(distributor.distribute(1));
    EXPECT_FALSE(distributor.is_queue_empty());
    EXPECT_THROW(distributor.front_pop(), std::bad_function_call);
}

TEST(Distributor, SetFunctionCanBeReplacedBetweenBatches)
{
    Distributor<int, int> distributor(1);

    distributor.set_function([](int value) { return value + 1; });
    distributor.distribute(1);
    EXPECT_EQ(distributor.front_pop(), 2);

    distributor.set_function([](int value) { return value * 10; });
    distributor.distribute(1);
    EXPECT_EQ(distributor.front_pop(), 10);
}

TEST(Distributor, IsNonCopyable)
{
    static_assert(!std::is_copy_constructible<Distributor<int, int> >::value,
                  "Distributor binds `this` into its callback and owns a thread pool");
    static_assert(!std::is_copy_assignable<Distributor<int, int> >::value,
                  "Distributor binds `this` into its callback and owns a thread pool");
    SUCCEED();
}

// ----------------------------------------------------------------------------
// Source
// ----------------------------------------------------------------------------

TEST(Source, HasNoOutputCallbackUntilConnected)
{
    Test_Source<int> source;
    EXPECT_FALSE(source.has_output_callback());
}

TEST(Source, ConnectToDistributorRoutesEmittedValuesIntoTheJobQueue)
{
    Distributor<int, int> distributor(2);
    distributor.set_function([](int value) { return value * 2; });

    Test_Source<int> source;
    source.connect(&distributor);
    ASSERT_TRUE(source.has_output_callback());

    source.emit(4);
    source.emit(5);

    EXPECT_EQ(distributor.front_pop(), 8);
    EXPECT_EQ(distributor.front_pop(), 10);
}

TEST(Source, ConnectDistributorAliasBehavesLikeConnect)
{
    Distributor<int, std::string> distributor(1);
    distributor.set_function([](int value) { return std::to_string(value); });

    Test_Source<int> source;
    source.connect_distributor(&distributor);

    source.emit(11);

    EXPECT_EQ(distributor.front_pop(), "11");
}

TEST(Source, ConnectToSinkCallsTheSinkOnTheEmittingThread)
{
    Collector<int> collector;
    Sink<int> sink;
    const std::thread::id emitting_thread = std::this_thread::get_id();
    std::thread::id callback_thread;
    sink.set_function(
        [&](int value)
        {
            callback_thread = std::this_thread::get_id();
            collector.add(value);
        });

    Test_Source<int> source;
    source.connect(&sink);
    source.emit(3);

    // connect(Sink*) binds sink_function directly: no worker thread involved.
    EXPECT_EQ(callback_thread, emitting_thread);
    EXPECT_EQ(collector.values(), (std::vector<int>{3}));
}

TEST(Source, ConnectSinkAliasBehavesLikeConnect)
{
    Collector<int> collector;
    Sink<int> sink;
    sink.set_function(collector.callback());

    Test_Source<int> source;
    source.connect_sink(&sink);
    source.emit(8);

    EXPECT_EQ(collector.values(), (std::vector<int>{8}));
}

TEST(Source, ReconnectingReplacesThePreviousDestination)
{
    Collector<int> first;
    Collector<int> second;
    Sink<int> sink_a;
    Sink<int> sink_b;
    sink_a.set_function(first.callback());
    sink_b.set_function(second.callback());

    Test_Source<int> source;
    source.connect(&sink_a);
    source.emit(1);
    source.connect(&sink_b);
    source.emit(2);

    EXPECT_EQ(first.values(), (std::vector<int>{1}));
    EXPECT_EQ(second.values(), (std::vector<int>{2}));
}

// ----------------------------------------------------------------------------
// Sink
// ----------------------------------------------------------------------------

TEST(Sink, StopWithoutStartIsSafe)
{
    Sink<int> sink;
    EXPECT_NO_THROW(sink.stop());
    EXPECT_NO_THROW(sink.stop());
}

TEST(Sink, WaitAndStopWithoutAConnectedDistributorReturnsImmediately)
{
    Sink<int> sink;
    sink.set_function([](int) {});
    EXPECT_NO_THROW(sink.wait_and_stop());
}

TEST(Sink, SinkFunctionInvokesTheConfiguredCallback)
{
    Collector<int> collector;
    Sink<int> sink;
    sink.set_function(collector.callback());

    sink.sink_function(1);
    sink.sink_function(2);

    EXPECT_EQ(collector.values(), (std::vector<int>{1, 2}));
}

TEST(Sink, SinkFunctionWithoutACallbackThrowsBadFunctionCall)
{
    // The direct path has no null check, unlike the worker path below. A Source
    // wired straight to an unconfigured Sink therefore throws into the source.
    Sink<int> sink;
    EXPECT_THROW(sink.sink_function(1), std::bad_function_call);
}

TEST(Sink, IsNonCopyable)
{
    static_assert(!std::is_copy_constructible<Sink<int> >::value,
                  "Sink owns a worker thread");
    static_assert(!std::is_copy_assignable<Sink<int> >::value, "Sink owns a worker thread");
    SUCCEED();
}

TEST(Sink, WorkerDrainsEveryBlockFromTheConnectedDistributor)
{
    constexpr int kCount = 25;
    Collector<int> collector;

    Distributor<int, int> distributor(3);
    distributor.set_function([](int value) { return value * 2; });

    Sink<int> sink;
    sink.connect(&distributor);
    sink.set_function(collector.callback());
    sink.start();

    for (int i = 0; i < kCount; i++)
    {
        distributor.distribute(i);
    }
    sink.wait_and_stop();

    std::vector<int> got = collector.values();
    ASSERT_EQ(got.size(), static_cast<size_t>(kCount));
    for (int i = 0; i < kCount; i++)
    {
        EXPECT_EQ(got[i], i * 2) << "at index " << i;
    }
    EXPECT_TRUE(distributor.is_queue_empty());
}

TEST(Sink, WorkerKeepsGoingAfterTheCallbackThrows)
{
    constexpr int kCount = 10;
    Collector<int> collector;

    Distributor<int, int> distributor(1);
    distributor.set_function([](int value) { return value; });

    Sink<int> sink;
    sink.connect(&distributor);
    sink.set_function(
        [&collector](int value)
        {
            if (value == 3)
            {
                throw std::runtime_error("sink failure");
            }
            collector.add(value);
        });
    sink.start();

    for (int i = 0; i < kCount; i++)
    {
        distributor.distribute(i);
    }
    sink.wait_and_stop();

    std::vector<int> got = collector.values();
    ASSERT_EQ(got.size(), static_cast<size_t>(kCount - 1));
    for (int value : got)
    {
        EXPECT_NE(value, 3);
    }
    EXPECT_EQ(got.back(), kCount - 1) << "blocks after the failure were dropped";
}

TEST(Sink, WorkerKeepsGoingAfterAFittingJobThrows)
{
    constexpr int kCount = 10;
    Collector<int> collector;

    Distributor<int, int> distributor(1);
    distributor.set_function(
        [](int value) -> int
        {
            if (value == 4)
            {
                throw std::runtime_error("fit failure");
            }
            return value;
        });

    Sink<int> sink;
    sink.connect(&distributor);
    sink.set_function(collector.callback());
    sink.start();

    for (int i = 0; i < kCount; i++)
    {
        distributor.distribute(i);
    }
    sink.wait_and_stop();

    std::vector<int> got = collector.values();
    ASSERT_EQ(got.size(), static_cast<size_t>(kCount - 1));
    for (int value : got)
    {
        EXPECT_NE(value, 4);
    }
}

TEST(Sink, WorkerDropsBlocksWhenNoCallbackIsConfigured)
{
    // Unlike sink_function(), the worker loop null-checks the callback and
    // logs instead of letting bad_function_call kill the thread.
    Distributor<int, int> distributor(1);
    distributor.set_function([](int value) { return value; });

    Sink<int> sink;
    sink.connect(&distributor);
    sink.start();

    for (int i = 0; i < 5; i++)
    {
        distributor.distribute(i);
    }
    EXPECT_NO_THROW(sink.wait_and_stop());
    EXPECT_TRUE(distributor.is_queue_empty());
}

TEST(Sink, StartTwiceRestartsTheWorkerWithoutLosingBlocks)
{
    constexpr int kCount = 8;
    Collector<int> collector;

    Distributor<int, int> distributor(2);
    distributor.set_function([](int value) { return value; });

    Sink<int> sink;
    sink.connect(&distributor);
    sink.set_function(collector.callback());
    sink.start();
    sink.start();

    for (int i = 0; i < kCount; i++)
    {
        distributor.distribute(i);
    }
    sink.wait_and_stop();

    EXPECT_EQ(collector.size(), static_cast<size_t>(kCount));
}

TEST(Sink, StopIsIdempotentAfterAStart)
{
    Distributor<int, int> distributor(1);
    distributor.set_function([](int value) { return value; });

    Sink<int> sink;
    sink.connect(&distributor);
    sink.set_function([](int) {});
    sink.start();

    EXPECT_NO_THROW(sink.stop());
    EXPECT_NO_THROW(sink.stop());
    EXPECT_NO_THROW(sink.wait_and_stop());
}

TEST(Sink, DestructorJoinsARunningWorker)
{
    Collector<int> collector;
    Distributor<int, int> distributor(1);
    distributor.set_function([](int value) { return value; });

    {
        Sink<int> sink;
        sink.connect(&distributor);
        sink.set_function(collector.callback());
        sink.start();
        distributor.distribute(1);
        ASSERT_TRUE(collector.wait_for_size(1));
        // No stop() call: ~Sink must join the worker.
    }

    EXPECT_EQ(collector.size(), 1u);
}

TEST(Sink, FullSourceDistributorSinkChainDeliversEveryBlock)
{
    constexpr int kCount = 40;
    using Payload = std::shared_ptr<int>;
    Collector<int> collector;

    Distributor<Payload, Payload> distributor(4);
    distributor.set_function(
        [](Payload block)
        {
            (*block) *= 2;
            return block;
        });

    Sink<Payload> sink;
    sink.connect(&distributor);
    sink.set_function([&collector](Payload block) { collector.add(*block); });

    Test_Source<Payload> source;
    source.connect(&distributor);

    sink.start();
    for (int i = 0; i < kCount; i++)
    {
        source.emit(std::make_shared<int>(i));
    }
    sink.wait_and_stop();

    std::vector<int> got = collector.values();
    ASSERT_EQ(got.size(), static_cast<size_t>(kCount));
    for (int i = 0; i < kCount; i++)
    {
        EXPECT_EQ(got[i], i * 2) << "at index " << i;
    }
}

// ----------------------------------------------------------------------------
// Pipeline
// ----------------------------------------------------------------------------

template<typename T, typename = void>
struct has_callback_connect : std::false_type
{
};
template<typename T>
struct has_callback_connect<
    T,
    std::void_t<decltype(std::declval<T&>().connect(std::declval<std::function<void (int)> >()))> >
    : std::true_type
{
};

template<typename T, typename = void>
struct has_get_job_queue : std::false_type
{
};
template<typename T>
struct has_get_job_queue<T, std::void_t<decltype(std::declval<T&>().get_job_queue())> >
    : std::true_type
{
};

template<typename T, typename = void>
struct has_set_function_void_ptr : std::false_type
{
};
template<typename T>
struct has_set_function_void_ptr<
    T,
    std::void_t<decltype(std::declval<T&>().set_function(std::declval<std::function<int (void*)> >()))> >
    : std::true_type
{
};

// workflow::Simple_Pipeline (src/workflow/pipeline.h:69-99) is dead code that
// cannot be instantiated: its constructor calls Source::connect(callback),
// Distributor::connect(queue) and Sink::get_job_queue(), and its
// set_producer_func() calls Source::set_function() - none of which exist on the
// current Source/Distributor/Sink. It is never instantiated anywhere in the
// tree (pipeline.cpp is entirely commented out), so this only bites whoever
// tries to use it next. These assertions pin the mismatch instead of writing a
// test that would not compile.
TEST(SimplePipeline, RequiredSourceAndSinkApiDoesNotExist)
{
    static_assert(!has_callback_connect<Source<int> >::value,
                  "Source::connect(std::function) now exists; Simple_Pipeline can be revived");
    static_assert(!has_set_function_void_ptr<Source<int> >::value,
                  "Source::set_function now exists; Simple_Pipeline can be revived");
    static_assert(!has_get_job_queue<Sink<int> >::value,
                  "Sink::get_job_queue() now exists; Simple_Pipeline can be revived");
    static_assert(!has_get_job_queue<Distributor<int, int> >::value,
                  "Distributor::get_job_queue() now exists");
    SUCCEED();
}

// Enabling this test would make the translation unit fail to compile, because
// instantiating Simple_Pipeline<int> instantiates the broken constructor above.
TEST(SimplePipeline, DISABLED_CanBeConstructedAndRun)
{
    FAIL() << "workflow::Simple_Pipeline cannot be instantiated: its constructor calls "
              "Source::connect(callback), Distributor::connect(queue) and Sink::get_job_queue(), "
              "none of which exist (src/workflow/pipeline.h:69-99)";
}

} // namespace
