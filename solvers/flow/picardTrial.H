#ifndef MUFLOWRT_PICARD_TRIAL_H
#define MUFLOWRT_PICARD_TRIAL_H

#include "Time.H"

namespace muFlowTime
{

// Give each attempt the same next index. Only the accepted step may advance
// OpenFOAM's write/stop controls or become the previous deltaT on the next step.
class PicardTrial
{
    Foam::TimeState& clock_;
    const Foam::TimeState start_;

public:
    explicit PicardTrial(Foam::Time& time)
    :
        clock_(time),
        start_(time.subCycle(1))
    {
        // subCycle rewinds on entry. Stage the increment without write effects,
        // then leave subcycle mode so solver residuals use the trial index.
        clock_ = start_;
        ++time;
        const Foam::TimeState trial(clock_);
        time.endSubCycle();
        clock_ = trial;
    }

    PicardTrial(const PicardTrial&) = delete;
    void operator=(const PicardTrial&) = delete;

    ~PicardTrial()
    {
        clock_ = start_;
    }
};

}

#endif
