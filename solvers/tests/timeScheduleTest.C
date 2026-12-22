#include "../timeSchedule.H"
#include "../picardRetry.H"
#include <filesystem>
#include <chrono>
#include <iomanip>
#include <iostream>

namespace fs = std::filesystem;
const double never = 1e30;

void require(bool condition, const char* message)
{
    if (!condition) {throw std::runtime_error(message);}
}

template<class Operation>
void rejects(Operation operation)
{
    bool rejected = false;
    try {operation();}
    catch (const std::runtime_error&) {rejected = true;}
    require(rejected, "invalid input was accepted");
}

void writeFrames(const fs::path& path, const std::vector<double>& times)
{
    std::ofstream data(path, std::ios::binary);
    std::ofstream companion(path.string()+".times");
    companion << std::setprecision(17);
    for (std::size_t index=0; index<times.size(); ++index)
    {
        const float values[4] = {float(times[index]), 0, float(10+index), 0};
        data.write(reinterpret_cast<const char*>(values), sizeof(values));
        companion << times[index] << '\n';
    }
}

void checkPicardRetries()
{
    using namespace muFlowTime;
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double infinity = std::numeric_limits<double>::infinity();
    require(!invalidPicardControls(20, 0.01, 10, true, 0.5), "valid Picard controls");
    require(invalidPicardControls(0, 0.01, 10, true, 0.5), "zero maxIter");
    require(invalidPicardControls(20, nan, 10, true, 0.5), "nonfinite tolerance");
    require(invalidPicardControls(20, 0.01, -1, true, 0.5), "negative retries");
    for (double factor : {-1.0, 0.0, 1.0, 1.5, nan, infinity})
    {
        require(invalidPicardControls(20, 0.01, 10, true, factor), "invalid reduction");
    }
    require(!invalidPicardControls(20, 0.01, 0, true, 1.0), "disabled reduction");
    require(!invalidPicardControls(20, 0.01, 10, false, 1.0), "fixed steps");

    require(continuePicard(1.0, 0.01, 19, 20), "attempt stopped before maxIter");
    require(!continuePicard(1.0, 0.01, 20, 20), "attempt exceeded maxIter");
    require(!continuePicard(nan, 0.01, 1, 20), "NaN must stop iteration immediately");
    require(!continuePicard(0.01, 0.01, 20, 20), "converged on final iteration");
    require(picardDecision(0.01, 0.01, 0, 0, 0.0, 1.0, 1e-8, 0.5).action
        == PicardAction::accept, "last iteration accepted with retries disabled");

    double end = 1;
    for (int retries=0; retries<10; ++retries)
    {
        const auto decision = picardDecision
        (
            1.0, 0.01, retries, defaultMaxRetries, 0.0, end, 1e-8, 0.5
        );
        require(decision.action == PicardAction::retry, "early retry exhaustion");
        require(decision.duration == end/2, "step was not halved");
        end = decision.duration;
    }
    const auto decide = [end](double residual, int retries, int limit=defaultMaxRetries)
    {
        return picardDecision(residual, 0.01, retries, limit, 0.0, end, 1e-8, 0.5).action;
    };
    require(decide(1, 10) == PicardAction::stop, "more than eleven attempts");
    require(decide(0.01, 10) == PicardAction::accept, "convergence at limit");
    require(decide(1, 0) == PicardAction::retry, "new step must have full allowance");
    require(decide(1, 0, 0) == PicardAction::stop, "disabled retries");
    require(decide(1, 2, 2) == PicardAction::stop, "custom retry limit");
    require(decide(nan, 0) == PicardAction::stop, "NaN must be terminal");
    require(decide(infinity, 0) == PicardAction::stop, "infinity must be terminal");

    const auto reduce = [](double start, double target, double minimum)
    {
        return picardDecision(1.0, 0.01, 0, 10, start, target, minimum, 0.25);
    };
    require(reduce(0, 1, 0.1).duration == 0.25, "custom reduction factor");
    require(reduce(0, 0.2, 0.1).duration == 0.1, "clamp to minimum");
    require(reduce(0, 0.1, 0.1).action == PicardAction::stop, "at minimum");
    require(reduce(0, 0.01, 0.1).action == PicardAction::stop, "short event step");
    require(reduce(1, std::nextafter(1.0, 2.0), 1e-20).action == PicardAction::stop,
        "unrepresentable advance");
    const auto sameTarget = picardDecision
    (
        1.0, 0.01, 0, 10, 1.0, std::nextafter(1.0, 2.0), 1e-20, 0.9
    );
    require(sameTarget.action == PicardAction::stop, "retry rounded to the failed target");

    // An output and a boundary share a target. Rejecting it consumes neither.
    const double target = stepEnd(3.0, 2.0, 3.5, 3.5, never, 5.0);
    const auto retry = picardDecision(1.0, 0.01, 0, 10, 3.0, target, 1e-8, 0.5);
    const double accepted = stepEnd(3.0, retry.duration, 3.5, 3.5, never, 5.0);
    require(accepted == 3.25, "halve the clipped attempt");
    require(stepEnd(accepted, 1.0, 3.5, 3.5, never, 5.0) == target,
        "pending output and boundary were skipped");
}

void checkReactionCadence
(
    const int transportSteps,
    const std::vector<int>& expectedCalls
)
{
    const int reactionSteps = -5;
    const double endTime = transportSteps*0.4;
    int transportCount = 0;
    double lastReactionTime = 0;
    double reactedTime = 0;
    std::vector<int> calls;
    for (int step=1; step<=transportSteps; ++step)
    {
        const double start = (step-1)*0.4;
        double time = step*0.4;
        if (step == 4)
        {
            const auto retry = muFlowTime::picardDecision
            (
                1.0, 0.01, 0, 10, start, start+0.8, 1e-8, 0.5
            );
            time = muFlowTime::stepEnd(start, retry.duration, never, never, never, endTime);
        }
        ++transportCount;
        if (transportCount > -reactionSteps-1) {transportCount = 0;}
        if (muFlowTime::reactionDue
            (reactionSteps, transportCount, time, never, endTime, lastReactionTime))
        {
            calls.push_back(step);
            reactedTime += time-lastReactionTime;
            lastReactionTime = time;
            require(!muFlowTime::reactionDue
                (reactionSteps, transportCount, time, never, endTime, lastReactionTime),
                "chemistry must not repeat at an already reacted endpoint");
        }
    }
    require(calls == expectedCalls, "normal chemistry cadence changed");
    require(lastReactionTime == endTime, "final chemistry was omitted");
    require(std::abs(reactedTime-endTime) < 1e-12, "chemistry interval was skipped or repeated");
}

int main()
{
    const fs::path scratch = fs::temp_directory_path()/
        ("muflowrt-time-test-"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
    fs::create_directory(scratch);
    try
    {
        const fs::path path = scratch/"hfix";
        writeFrames(path, {0, 10, 100.125});
        auto read = [&](int frame, int version=2)
        {
            return muFlowTime::readBoundaryFrame<double>(path.string(), frame, 1, version, never);
        };
        require(read(0).nextTime == 10 && read(0).data[2] == 10, "initial boundary");
        require(read(1).nextTime == 100.125 && read(1).data[2] == 11, "second boundary");
        require(read(2).nextTime == never && read(2).data[2] == 12, "EOF must hold last frame");
        require(read(1, 1).nextTime == 100.125, "legacy binary reader");
        rejects([&] {read(3);});
        rejects([&] {read(-1);});
        rejects([&] {read(0, 3);});

        // These distinct event times collapse to one float32 timestamp.
        writeFrames(path, {0, 100.000001, 100.000002});
        require(read(0).nextTime == 100.000001, "precise first event");
        require(read(1).nextTime == 100.000002, "precise second event");
        rejects([&] {read(0, 1);});
        fs::remove(path.string()+".times");
        rejects([&] {read(0);});
        writeFrames(path, {0, 10});
        {std::ofstream companion(path.string()+".times"); companion << "0\n";}
        rejects([&] {read(0);});
        {std::ofstream companion(path.string()+".times"); companion << "0\n0\n";}
        rejects([&] {read(0);});
        {std::ofstream companion(path.string()+".times"); companion << "0\ninvalid\n";}
        rejects([&] {read(0);});
        writeFrames(path, {0, 10});
        fs::resize_file(path, fs::file_size(path)-1);
        rejects([&] {read(0);});

        auto step = [](double time, double dt, double output, double boundary, double reaction, double end)
        {
            return muFlowTime::stepEnd(time, dt, output, boundary, reaction, end);
        };
        require(step(0, 100, 1, 10, never, 800) == 1, "startup must not skip first output");
        require(step(7.94286, 3.82334, 50, 10, never, 800) == 10, "boundary before output");
        require(step(9, 5, 10, 10, 10, 800) == 10, "simultaneous events");
        require(step(100, 100, 150, never, 112.5, 800) == 112.5, "reaction subdivision");
        require(step(799.999999, 100, 800, never, never, 800) == 800, "final short step");
        require(step(100, 100, 150, never, never, 800) == 150, "restart pending output");
        require(step(0, 100, 100, never, never, 100) == 100, "single output");
        require(step(100.000001, 1, 100.000002, never, never, 800) == 100.000002, "close output times");
        rejects([&] {step(1, 0, 50, never, never, 800);});
        rejects([&] {step(1, 1, 1, never, never, 800);});
        rejects([&] {step(1e20, 1, never, never, never, 1e25);});

        checkPicardRetries();
        checkReactionCadence(1, {1});
        checkReactionCadence(13, {4, 9, 13});
        checkReactionCadence(14, {4, 9, 14});
        require(!muFlowTime::reactionDue(-5, 0, 0.0, never, 0.0, 0.0),
            "zero-duration final chemistry");
        require(muFlowTime::reactionDue(-5, 1, 5.0, never, 5.0, 4.9116),
            "benchmark final chemistry remainder");

        // Positive subdivisions retain their events, including the final one.
        double chemistryTime = 0;
        double lastReactionTime = 0;
        int reactionCount = 1;
        bool rejectedHalf = false;
        std::vector<double> reactionTimes;
        while (chemistryTime < 1)
        {
            const double reactionTime = reactionCount*0.25;
            double endpoint = step(chemistryTime, 0.1, 1.0, never, reactionTime, 1.0);
            if (endpoint == 0.5 && !rejectedHalf)
            {
                rejectedHalf = true;
                const auto retry = muFlowTime::picardDecision
                (
                    1.0, 0.01, 0, 10, chemistryTime, endpoint, 1e-8, 0.5
                );
                endpoint = step(chemistryTime, retry.duration, 1.0, never, reactionTime, 1.0);
                require(endpoint < 0.5, "rejected chemistry time was consumed");
            }
            chemistryTime = endpoint;
            if (muFlowTime::reactionDue
                (4, 0, chemistryTime, reactionTime, 1.0, lastReactionTime))
            {
                reactionTimes.push_back(chemistryTime);
                lastReactionTime = chemistryTime;
                ++reactionCount;
            }
        }
        require(rejectedHalf, "the chemistry test must reject one attempt");
        require(reactionTimes == std::vector<double>({0.25, 0.5, 0.75, 1.0}),
            "positive chemistry events changed or final reaction was duplicated");

        // Exercise repeated adaptive advances through the flow3d write schedule.
        double time = 0;
        double dt = 1;
        for (double output=50; output<=800; output+=50)
        {
            while (time < output)
            {
                const double boundary = time < 10 ? 10 : never;
                time = step(time, dt, output, boundary, never, 800);
                dt = std::min(100.0, dt*1.4);
            }
            require(time == output, "accepted output drifted");
        }
        require(time == 800, "solver schedule overshot final output");
        fs::remove_all(scratch);
        std::cout << "Picard retry, time scheduling, chemistry cadence, and boundary reader checks passed\n";
    }
    catch (...)
    {
        fs::remove_all(scratch);
        throw;
    }
}
