// Keep old-time fields at the same trial index throughout recovery. OpenFOAM's
// force assignment (==) also restores values on fixed-value patches.
hp1 == hp;
sw1 == sw;
const volScalarField savedSwIter(sw_tmp);
const surfaceScalarField savedFlux(phiw);
const volVectorField savedVelocity(Uw);

const auto finiteScalar = [](scalar value) {return std::isfinite(value);};
const auto finiteVector = [](const vector& value)
{
    return std::isfinite(value.x()) && std::isfinite(value.y()) && std::isfinite(value.z());
};
const auto finiteField = [](const auto& field, const auto& finite)
{
    const auto& values = field.primitiveField();
    if (!std::all_of(values.begin(), values.end(), finite)) {return false;}
    for (const auto& patch : field.boundaryField())
    {
        if (!std::all_of(patch.begin(), patch.end(), finite)) {return false;}
    }
    return true;
};

const label retryLimit = adjustTimeStep ? maxRetries : 0;
label retries = 0;
const auto logRejection = [&]()
{
    Info << "Picard retry: last accepted " << presentTime
        << " attempted deltaT " << stepTime-presentTime
        << " iterations " << iterPicard << " tolerance " << tolPicard
        << " retries used " << retries << '/' << retryLimit;
};
const auto solveAttempt = [&]()
{
    const muFlowTime::PicardTrial trial(runTime);
    if (retries)
    {
        // Restore at n+1, never while the clock is back at n between trials.
        // hpEqn stores fresh previous iterates and rebuilds sources and rates.
        hp == hp1;
        sw == sw1;
        sw_tmp == savedSwIter;
        phiw == savedFlux;
        Uw == savedVelocity;
        Residuals<scalar>::New(mesh).erase(hp.name());
    }
    correctWaterFlux();
    iterPicard = 0;
    float residu0 = 1000;
    do
    {
        ++iterPicard;
        sw = sw_tmp;
        #include "updateThetaFields.H"
        #include "hpEqn.H"

        // A maximum reduction alone can hide a NaN in an individual cell.
        const bool validPressure =
            pressureSolve.converged() && !pressureSolve.singular()
         && std::isfinite(residu) && std::isfinite(pressureSolve.finalResidual());
        if (!validPressure || !finiteField(hp, finiteScalar)
            || !finiteField(sw, finiteScalar) || !finiteField(sw_tmp, finiteScalar)
            || !finiteField(phiw, finiteScalar) || !finiteField(Uw, finiteVector))
        {
            const char* reason = validPressure ? "nonfinite flow field" : "pressure solve failed";
            logRejection();
            Info << " pressure residual " << pressureSolve.finalResidual()
                << " linear iterations " << pressureSolve.nIterations()
                << " converged " << pressureSolve.converged()
                << " singular " << pressureSolve.singular()
                << " stopping: " << reason << endl;
            FatalErrorInFunction << reason << " after accepted time " << presentTime
                << "; rejected step was not written" << exit(FatalError);
        }

        // Preserve the original lagged saturation residual and relaxation order.
        resPicard = gMax((mag(sw-sw_tmp)*200)->internalField());
        if (residu > residu0) {hp = hp*0.75 + hp.prevIter()*0.25;}
        sw_tmp = sw;
        residu0 = residu;
    }
    while (muFlowTime::continuePicard(resPicard, tolPicard, iterPicard, maxIterPicard));
    Info << "Picard nb iterations : " << iterPicard << endl;
};

while (true)
{
    solveAttempt();
    const auto decision = muFlowTime::picardDecision
    (
        resPicard, tolPicard, retries, retryLimit,
        presentTime, stepTime, minDeltaT, dTFactDecrease
    );
    if (decision.action == muFlowTime::PicardAction::accept) {break;}

    logRejection();
    Info << " residual " << resPicard;
    if (decision.action == muFlowTime::PicardAction::stop)
    {
        Info << " stopping: " << decision.reason << endl;
        FatalErrorInFunction << "Unsaturated Picard solve failed after accepted time "
            << presentTime << " (" << decision.reason << "); rejected step was not written"
            << exit(FatalError);
    }

    ++retries;
    newDeltaT = decision.duration;
    prepareStep();
    Info << " next deltaT " << stepTime-presentTime << endl;
}

advanceStep();
deltaTFact = iterPicard <= nIterStability ? 1.2 : 1.;
newDeltaT = min(deltaTFact*(retries ? dt : newDeltaT), maxDeltaT);
#include "updateThetaFields.H"
