I received an email from Brian Ripley on 2026-12-20 to fix the issues on
https://cran.r-project.org/web/checks/check_results_GauPro.html before
2027-01-11.

There was a test failure. I actually fixed it last week.
I was waiting to submit until making some other changes,
but since CRAN is shutting down for two weeks
and I don't want to get delisted, I am submitting this now.

There are a few other minor bug fixes and features also in this change,
but the main reason for this update is to fix the CRAN failure.

Note that the Mac OS build checks didn't work due to system issues, not my code.


## Test environments
* local Windows 11 install, R 4.6.2
* R-hub builder (multiple)
* Ubuntu via GitHub Actions
* Win-builder (devel and release)
* Mac-builder

## R CMD check results

(Note to self: check Rhub with rhub::rhub_check(), then 1,3,5,23,24,26,33,34)
(Note to self: look in scratch/check_depends_only.R for _R_CHECK_DEPENDS_ONLY_)

* local Windows 11 (12/21/26): 0 errors/warnings/notes

* local Windows 11, _R_CHECK_DEPENDS_ONLY_=TRUE (12/21/26): 0 errors/warnings/notes

* GitHub Actions, Ubuntu (11/19/25): OK

* R-Hub
  intel (12/21/26): OK
  mkl (12/21/26): OK
  linux (R-devel) (12/21/26): OK
  macos (R-devel) (12/21/26): N/A, unable to run it ("Failed to get R devel")
  ubuntu-release (12/21/26): 1 NOTE for slow test
  ubuntu-next (12/21/26): 2 NOTEs for slow test and rebuilding vignette
  windows (R-devel) (12/21/26): OK
  gcc16 (12/21/26): OK

* Win-Builder, devel (12/21/26): OK

* Win-Builder, release (12/21/26): OK

* macOS builder, devel (12/21/25): N/A, unable to run it (HTTP 502 Bad Gateway)

* macOS builder, release (12/21/26): N/A, unable to run it (HTTP 502 Bad Gateway)

## Downstream dependencies

* comparer: This is another one of my packages. I checked it on my
laptop and it was OK. The only code change to this package was a test, so it
shouldn't affect anything else.
