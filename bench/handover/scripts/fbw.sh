# fbw.sh <tag>: quick build of the spare worktree to bzk-run-<tag>; fbw.<tag> ends "built" or with the error
S=/tmp/kl; cd $S/wt/kernel; rm -f $S/fbw.$1
CARGO_INCREMENTAL=1 CARGO_PROFILE_RELEASE_LTO=false CARGO_PROFILE_RELEASE_CODEGEN_UNITS=16 CARGO_TARGET_DIR=$S/tgt-wt cargo build --release --bin bzk-run > $S/fbw.part 2>&1 && cp $S/tgt-wt/release/bzk-run $S/bzk-run-$1 && echo built >> $S/fbw.part
mv $S/fbw.part $S/fbw.$1
