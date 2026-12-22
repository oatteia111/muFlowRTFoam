# Time scheduling and unsaturated Picard checks

## Standalone checks

From the repository root in the existing MSYS2 UCRT64 toolchain, compile and
run the checks against the solver's scheduling and retry helpers.

```sh
sh solvers/make-version.sh
g++ -std=c++17 -Wall -Wextra -pedantic -Isolvers solvers/tests/timeScheduleTest.C -o /tmp/muflowrt-time-test.exe
/tmp/muflowrt-time-test.exe
```

These checks cover exact event clipping, startup, single/final output, close
fractional events, a restart's next target, malformed schedules, precise and
legacy boundary files, safe EOF, normal chemistry cadence, and completion of
the final chemistry interval without duplicate calls. They also exercise retry
limits, timestep reduction, terminal errors and pending events after rejection.
They do not validate OpenFOAM field history, PHREEQC, equation assembly, restart
restoration or the complete solver loop.

## Unsaturated Picard retries

Retries apply to `flowType 3` with `timeStepControl Picard` and `coupling == 0`,
including cases with subsequent transport or chemistry. Existing exports need
no edits. The coupled, two-phase and electrokinetic Picard loops are unchanged.

- In `system/fvSolution`, the `Picard` entry `maxRetries` defaults to 10 extra
  attempts per step (11 attempts total). Use a nonnegative integer. Zero stops
  on the first failure. Acceptance resets the count. `maxIter` limits iterations
  within each attempt. Convergence on the last iteration counts as success.
- In `system/controlDict`, `adjustTimeStep false;` disables retries. With retries
  enabled, `dTFactDecrease` must be finite and strictly between 0 and 1. Its
  default of 0.5 halves the duration actually attempted after event clipping.
  For example, a 0.364-day proposal clipped to 0.04 days retries at 0.02 days.
- Only a finite Picard residual above tolerance at the iteration limit can
  trigger recovery. A failed pressure solve or nonfinite value is terminal.
  Each retry starts from the last accepted state. Reductions stop at
  `minDeltaT` or when no earlier target can advance time. An event may shorten
  a step below that floor. Failure there is terminal. After recovery, timestep
  growth uses the smaller accepted duration.

Each rejection logs `Picard retry` with the last accepted time, attempted
duration, iterations, residual, tolerance, retry count and next duration or
stop reason. If the pressure solve fails or a field is nonfinite, the message
reports the linear solver's residual and status instead of a Picard residual.
Only accepted steps report `time =` to Arti3D. Rejections leave boundary,
reaction and output events pending.

## Manual solver acceptance

Use a freshly built solver and disposable copies of clean exports. Record
`muFlowRT --version`, the build, settings, accepted times, retries, output
times, exit status and comparison tolerances for each run. Keep these results
separate from the standalone checks.

1. **Generated column.** In Arti3D generate a 1D homogeneous unsaturated column
   with an entering flux, flow only and the default rain series. Export the
   100-cell case and run it unchanged with `muFlowRT -case <directory>`.
   Require recovery and exactly one output at each of days 72, 144, 216, 288,
   360 and 364. The first rejection can occur at a different time than in
   [issue #13](https://github.com/AnchorQEA/Arti3D-Binaries/issues/13).
2. **Previously successful case.** Run a case needing no retries with the
   original and updated solvers under identical conditions. Compare accepted
   times, iteration counts, pressure head, saturation and water budgets.
   Investigate any change.
3. **Recovery comparison.** Before the first rainfall change, find a starting
   duration `2h` that fails once and succeeds at `h`. Start at 0.364 days and
   halve successive candidates. In two fresh copies set `endTime` and the sole
   output in `constant/options/writetimes` to the numeric value of `2h`. Keep
   the time-unit header. Set initial `deltaT` to `2h` in one copy and `h` in
   the other. Requesting output at `h` would clip the first trial.

   Require both runs to accept only `h` and `2h`, with a single retry in the
   first run and none in the second. Choose another pair if necessary. Check
   that progress, buffered observations and `observation/budgetH.txt` each
   show both times exactly once. Compare the water budget, and at the sole
   output compare `hp`, `sw`, `Uw` and the `uniform/time` index, `deltaT` and
   `deltaT0`. Reactive runs also write the water flux field `phiw`.
4. **Sequential transport and chemistry.** Repeat the recovery comparison on
   short transport and reactive cases with matching accepted timesteps. Check
   concentrations, mass budgets, observations and reaction times against the
   clean runs. Only accepted steps advance transport and reaction counters.
   With four subdivisions of a single unit interval, expect reactions at
   0.25, 0.5, 0.75 and 1. With `reactionSteps = -5` and 13 accepted steps,
   expect reactions on steps 4, 9 and 13.
5. **Persistent failure.** Force repeated finite nonconvergence, for example
   by lowering `maxIter`. Check for a nonzero exit at the retry limit or
   timestep floor, a clear stop reason and no rejected progress or results.
   Repeat with `maxRetries 0;` and verify the first failure stops the run.

## Other scheduling regressions

Version 2 cases retain the four-float binary cell payload and provide one
double-precision timestamp per frame in `<boundary-file>.times`, starting at
zero. The final real frame is held indefinitely. `controlDict` must contain
`timeScheduleVersion 2;` and the exact end time, which must match the final
requested output. Unversioned cases use their original float32 timestamps and
configured end time; existing cases must be re-exported to remove padded ends.

After a normal solver build, use disposable, freshly exported copies of
`flow3d_onlythesetimes` and `flow3d_addzonetimes`. Verify:

- Outputs are `50, 100, ..., 800` and `10, 50, ..., 800`, respectively.
- Both solve to the boundary event at 10. The saved solution at 10 represents
  the preceding interval; the new boundary applies after 10.
- Final fields, `uniform/time`, observations, and budgets end at 800, with no
  801/804 output and no EOF-related collapse in fixed head.
- A deliberately nonconvergent Picard case exits nonzero without writing its
  rejected target. Check the same behavior for an injected PHREEQC failure.
- Nonreactive restart preserves the loaded time/index and selects the next
  pending output. Reactive restart and `reactionSteps=0` fail explicitly.
- Positive reaction subdivisions reach each event; flow-only runs have no
  reaction-interval timestep cap. Negative reaction cadence is unchanged before
  the final step. Chemistry runs at the final endpoint for any remaining elapsed
  time before observations, budgets, and output; a call already due there runs once.
- With `reactionSteps=-5`, a run ending off cadence adds one final chemistry call
  without adding a transport step. A run ending on cadence does not add a duplicate.
- Set `OMP_NUM_THREADS` before launching an OpenMP build and check the startup
  `PHREEQC thread count` message for the configured and requested counts.

Keep existing result directories and bundled binaries untouched during these
checks. Passing this standalone probe does not establish solver correctness.
