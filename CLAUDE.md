# Repository conventions

## Language

- **Write all new code, comments and documentation in English.** This applies to new files and also to new code added to an existing file.
- **Do not translate existing code, comments or documentation.** The history of these repositories is largely German. Rewriting it produces large, noisy diffs that bury the actual change and make `git blame` useless. Leave existing German text untouched, even while editing the code around it.
- **Write commit messages in English.** Keep the subject prefix in square brackets that the history already uses, for example: `[SerRob] Fix plot for vector-valued mode setting`.

This convention was introduced on 2026-08-15. Everything committed before that date is German by default; that is expected and must not be "fixed".

## Generated functions: the mex file can be older than its source

`serroblib_update_template_functions` decides whether to regenerate and recompile from the `'version', N` literal that `robotics/kinematics/robot_*.m.template` carries and that the generated function reports back in `Stats.version`. It deliberately does **not** compare file dates. Recompiling is expensive and would be triggered constantly, since regenerating an m-file bumps its mtime even when the content is unchanged.
`matlabfcn2mex` does compare the dates, but the updater only calls it once it has already decided to recompile, so that check is not reached in normal operation.

The consequence matters while a template is being developed: the version number is usually bumped once at the start, and every further edit within that version is invisible to the updater. If a mex file was compiled in between, the binary in `mdl_<N>dof/<Name>/tpl/` keeps computing the *old* algorithm while the m-file next to it already holds the new one — both labelled with the same version. This is a known and accepted trade-off, not a defect to fix; after changing a template and testing it, replace the affected mex files yourself.

Symptom: a test fails on an assertion whose numbers the current m-file cannot produce, and the same test passes with `use_mex_functions = false`. Confirm it by comparing the timestamps before suspecting the algorithm:

    ls -l --time-style=full-iso mdl_3dof/S3RRR1/tpl/S3RRR1_invkin_traj*.*

The same trap hit the parallel library in August 2026 (`P3RRR1_invkin_traj`: m-file 10:19, mex 08:40 of the same day, both at `'version', 13`). It cost a full test suite run and a day of bisecting commits that turned out to be innocent.

Rebuilding one function:

    serroblib_addtopath({'S3RRR1'}); % puts the tpl folder on the path
    matlabfcn2mex({'S3RRR1_invkin_traj'});

The first line is load-bearing. Without it `matlabfcn2mex` reports "m-Datei nicht gefunden", leaves the old binary in place and still returns, so the test repeats with the stale mex and the run looks unchanged.

## A stale generated function repairs itself, in three steps

`serroblib_update_template_functions` also *calls* each generated function once and treats an error as a reason to rebuild: attempt 1 recompiles the mex from the m-file, attempt 2 regenerates the m-file from the template and recompiles, attempt 3 gives up with `Auch beim dritten Versuch kein Erfolg`. So a test that fails once and passes on the second run of the same script is not flaky, and the repair writes regenerated m-files and mex binaries into this repo's working tree. `parrob_mdlbib/CLAUDE.md` holds the measured cost and the log lines to grep for; the PKM path calls into this one for the leg chains.

## Adding a robot from a headless driver

The order of the steps is in `README.MD`, section "Adding a robot by hand". What an agent's batch driver has to get right on top of it (learned adding the general 6R `S6RRRRRR1` on 2026-11-28; three starts were lost):

- **Order:** the post-processing scripts only run after `serroblib_generate_code`. Before it, `serroblib_create_robot_class` fails with `Unrecognized function or variable '<Name>_structural_kinematic_parameters'` after the warning that `mdl_Ndof/<Name>/hd` does not exist. Until the scripts have run, the new row holds `?` in phi_N_E, "Positionsbeeinflussendes Gelenk" and the six origin columns. The Maple input does not read phi_N_E, so the code generation is not affected by it.
- **Arguments:** `MDH_idx` comes from `serroblib_mdh_numparam2indexstruct` (`NaN` marks a free parameter). `EEdof0` is a char of 0 and 1, e.g. `'111111111'` for velocity, angular velocity and Euler-angle rates of the end effector. `serroblib_generate_code` with mode 4 generates the kinematics only.
- **Running the scripts:** they begin with `clear` and `clc`, and all except `write_structsynth_origin` carry `only_look_at_robot = {};`. Run an edited copy (those two lines commented, the filter set to the new robot) in the base workspace with `evalin('base', 'run(<copy>)')`, and write the copy as UTF-8: the comments hold umlauts. Each script rebuilds the bit arrays itself.
- **Side effects:** `write_structsynth_origin` has no filter and touches the whole library: it rewrites the origin columns of every table from `synthesis_result_lists`, regenerates the `*_in_DB.txt` lists and changes the file mode of the tables it rewrites. On origin/dev 0ed3064946 it dropped 3 stale names from `multi_dof_joints_in_DB.txt` and 14 from `prismatic_rod_chains_in_DB.txt` and printed 50 warnings `Zu bearbeitendes Modell ... nicht gefunden` (line 223) for names in the lists that have no table row. None of that belongs into the commit of a new robot: check `git diff` and revert it.
- **Reused numbers:** `serroblib_add_robot` takes the lowest free number, which can belong to a model deleted earlier, and `write_structsynth_origin` matches by name. Run `grep -x <Name> synthesis_result_lists/*.txt` right after `serroblib_add_robot`. The maintainer is reluctant to reuse a model number once logs or result files refer to it: report a reused number before going on, and set the origin flags by hand where a stale list entry would set them. Example: `S6RRRRRR1` was a result of the 3T3R synthesis (2aadad048c) and was deleted in 4f561825b3 (2019). Its number went to the general 6R in a5c660ea4e, and 5ad05a1048 dropped the stale list entry; the maintainer accepted the reuse because the old model had been gone for years.
- **Commit:** the table row and `mdl_Ndof/<Name>/hd` (the files `.gitignore` does not exclude), without the side effects above.
- **Freeze checks:** during `serroblib_generate_code` MATLAB idles in `system()` while `cmaple`/`mserver` work as its children. A check on the MATLAB process alone reports a frozen run; take the CPU of the whole unit (`cpu.stat` of its cgroup). The kinematics-only generation of the general 6R took 44 min on 2026-11-28; on 2026-11-16 the same step took 4 h 15 min, for reasons the log does not show.
- A fresh worktree has no `Sx_list.mat` (gitignored): run `serroblib_gen_bitarrays` before anything reads the database.

## The write lock is switched off in the maintainer's checkout

`git diff` in the maintainer's checkout shows a `return;` directly after the `function` line of `serroblib_writelock.m`, so no `.lock` file is ever written or waited for. This uncommitted change is deliberate (maintainer, 2026-11-29): do not revert it, and do not commit it along with other work. While debugging, a breakpoint that is left by stepping out of the function or by stopping the script skips the `'free'` call, and the lock file then stays behind. Every later process waits on a lock that nobody holds, up to its `patience`, which defaults to `inf`.

The consequence is that parallel sessions writing into the library from that checkout are not serialised by this repository. Where that matters -- several jobs regenerating or adding the same model -- the serialisation has to come from the caller, e.g. by chaining the jobs instead of running them side by side.
