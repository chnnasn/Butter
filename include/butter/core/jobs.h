#pragma once

#include <algorithm>
#include <atomic>
#include <condition_variable>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <mutex>
#include <thread>
#include <vector>

namespace butter::core {

using JobCallback = std::function<void(std::size_t begin, std::size_t end)>;

enum class JobMode : std::uint8_t {
    SingleThread = 0,
    InternalThreadPool = 1,
    ExternalJobSystem = 2
};

// Unified parallel task scheduling interface.
struct JobSystem {
    virtual ~JobSystem() = default;
    virtual void parallel_for(std::size_t count, std::size_t batch_size, JobCallback callback) = 0;
    virtual std::size_t worker_count() const noexcept { return 1; }
    virtual JobMode mode() const noexcept { return JobMode::SingleThread; }
};

class SingleThreadJobSystem final : public JobSystem {
  public:
    void parallel_for(std::size_t count, std::size_t batch_size, JobCallback callback) override {
        if (count == 0 || !callback)
            return;
        const std::size_t step = std::max<std::size_t>(1, batch_size);
        for (std::size_t begin = 0; begin < count; begin += step)
            callback(begin, std::min(count, begin + step));
    }
    std::size_t worker_count() const noexcept override { return 1; }
    JobMode mode() const noexcept override { return JobMode::SingleThread; }
};

// Optional header-only thread pool for Butter's parallel physics pipeline.
// Uses atomic batch claiming with deterministic join before returning.
class InternalThreadPool final : public JobSystem {
  public:
    explicit InternalThreadPool(std::size_t num_workers = 0) {
        if (num_workers == 0) {
            const unsigned hw = std::thread::hardware_concurrency();
            num_workers = hw > 1 ? static_cast<std::size_t>(hw - 1) : 0;
        }
        workers_.reserve(num_workers);
        for (std::size_t i = 0; i < num_workers; ++i) {
            workers_.emplace_back([this] { worker_loop(); });
        }
    }

    InternalThreadPool(const InternalThreadPool &) = delete;
    InternalThreadPool &operator=(const InternalThreadPool &) = delete;

    ~InternalThreadPool() override {
        {
            std::lock_guard<std::mutex> lock(mutex_);
            stop_ = true;
            ++generation_;
        }
        cv_work_.notify_all();
        for (auto &t : workers_)
            if (t.joinable())
                t.join();
    }

    void parallel_for(std::size_t count, std::size_t batch_size, JobCallback callback) override {
        if (count == 0 || !callback)
            return;
        const std::size_t step = std::max<std::size_t>(1, batch_size);
        if (workers_.empty() || count <= step) {
            for (std::size_t begin = 0; begin < count; begin += step)
                callback(begin, std::min(count, begin + step));
            return;
        }
        std::lock_guard<std::mutex> dispatch_lock(dispatch_mutex_);
        {
            std::lock_guard<std::mutex> lock(mutex_);
            job_fn_ = &callback;
            job_count_ = count;
            job_step_ = step;
            next_index_.store(0, std::memory_order_relaxed);
            active_workers_.store(workers_.size(), std::memory_order_relaxed);
            ++generation_;
        }
        cv_work_.notify_all();

        // Calling thread participates in claiming batches so there is no idle main-thread stall.
        execute_batches();

        std::unique_lock<std::mutex> lock(mutex_);
        cv_done_.wait(lock, [this] { return active_workers_.load(std::memory_order_acquire) == 0; });
        job_fn_ = nullptr;
    }

    std::size_t worker_count() const noexcept override { return workers_.size() + 1; }
    JobMode mode() const noexcept override { return JobMode::InternalThreadPool; }

  private:
    void execute_batches() {
        const std::size_t count = job_count_;
        const std::size_t step = job_step_;
        const auto *fn = job_fn_;
        for (;;) {
            const std::size_t begin = next_index_.fetch_add(step, std::memory_order_relaxed);
            if (begin >= count)
                break;
            (*fn)(begin, std::min(count, begin + step));
        }
    }

    void worker_loop() {
        std::uint64_t seen = 0;
        for (;;) {
            {
                std::unique_lock<std::mutex> lock(mutex_);
                cv_work_.wait(lock, [this, seen] { return stop_ || generation_ != seen; });
                if (stop_)
                    return;
                seen = generation_;
            }
            execute_batches();
            if (active_workers_.fetch_sub(1, std::memory_order_acq_rel) == 1) {
                std::lock_guard<std::mutex> lock(mutex_);
                cv_done_.notify_one();
            }
        }
    }

    std::vector<std::thread> workers_;
    std::mutex dispatch_mutex_;
    std::mutex mutex_;
    std::condition_variable cv_work_;
    std::condition_variable cv_done_;
    const JobCallback *job_fn_{nullptr};
    std::size_t job_count_{0};
    std::size_t job_step_{1};
    std::atomic<std::size_t> next_index_{0};
    std::atomic<std::size_t> active_workers_{0};
    std::uint64_t generation_{0};
    bool stop_{false};
};

// Adapter allowing an external engine scheduler (e.g., TomCat Engine) to drive Butter.
class ExternalJobSystem final : public JobSystem {
  public:
    using Dispatcher = std::function<void(std::size_t count, std::size_t batch_size, JobCallback)>;

    explicit ExternalJobSystem(Dispatcher dispatcher, std::size_t workers = 1)
        : dispatcher_(std::move(dispatcher)), workers_(std::max<std::size_t>(1, workers)) {}

    void parallel_for(std::size_t count, std::size_t batch_size, JobCallback callback) override {
        if (count == 0 || !callback)
            return;
        if (dispatcher_)
            dispatcher_(count, std::max<std::size_t>(1, batch_size), std::move(callback));
        else
            callback(0, count);
    }

    std::size_t worker_count() const noexcept override { return workers_; }
    JobMode mode() const noexcept override { return JobMode::ExternalJobSystem; }

  private:
    Dispatcher dispatcher_;
    std::size_t workers_{1};
};

// Bridge helper converting any JobSystem into World::Config::parallel_for.
inline std::function<void(std::size_t, const std::function<void(std::size_t)> &)>
make_world_parallel_for(JobSystem &jobs, std::size_t batch_size = 1) {
    return [&jobs, batch_size](std::size_t count, const std::function<void(std::size_t)> &fn) {
        jobs.parallel_for(count, batch_size, [&](std::size_t begin, std::size_t end) {
            for (std::size_t i = begin; i < end; ++i)
                fn(i);
        });
    };
}

} // namespace butter::core
