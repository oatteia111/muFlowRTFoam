#ifndef MUFLOWRT_PICARD_RETRY_H
#define MUFLOWRT_PICARD_RETRY_H

#include <algorithm>
#include <cmath>

namespace muFlowTime
{

constexpr int defaultMaxRetries = 10;

template<class Scalar, class Label>
const char* invalidPicardControls
(
    const Label maxIter,
    const Scalar tolerance,
    const Label maxRetries,
    const bool adaptive,
    const Scalar decrease
)
{
    if (maxIter < 1) {return "Picard maxIter must be positive";}
    if (!std::isfinite(tolerance) || tolerance < 0)
    {
        return "Picard tolerance must be finite and nonnegative";
    }
    if (maxRetries < 0) {return "Picard maxRetries must be nonnegative";}
    if (adaptive && maxRetries && !(decrease > 0 && decrease < 1))
    {
        return "dTFactDecrease must be strictly between zero and one";
    }
    return nullptr;
}

template<class Scalar, class Label>
bool continuePicard(Scalar residual, Scalar tolerance, Label iteration, Label maxIter)
{
    return iteration < maxIter && std::isfinite(residual) && residual > tolerance;
}

enum class PicardAction {accept, retry, stop};

template<class Scalar>
struct PicardDecision
{
    PicardAction action;
    Scalar duration;
    const char* reason;
};

// Called once per completed attempt. The endpoint already includes event clipping.
template<class Scalar, class Label>
PicardDecision<Scalar> picardDecision
(
    const Scalar residual,
    const Scalar tolerance,
    const Label retries,
    const Label maxRetries,
    const Scalar start,
    const Scalar endpoint,
    const Scalar minDeltaT,
    const Scalar decrease
)
{
    const auto stop = [](const char* reason)
    {
        return PicardDecision<Scalar>{PicardAction::stop, 0, reason};
    };
    if (!std::isfinite(residual)) {return stop("nonfinite Picard residual");}
    if (residual <= tolerance) {return {PicardAction::accept, endpoint-start, nullptr};}
    if (!maxRetries) {return stop("retries disabled");}
    if (retries >= maxRetries) {return stop("retry limit reached");}

    const Scalar attempted = endpoint-start;
    if (attempted <= minDeltaT) {return stop("minimum timestep reached");}
    const Scalar reduced = std::max(minDeltaT, attempted*decrease);
    // Rounding at large start times can produce the same target or no advance.
    if (!(start+reduced > start && start+reduced < endpoint))
    {
        return stop("no shorter representable timestep");
    }
    return {PicardAction::retry, reduced, nullptr};
}

}

#endif
