# ops

Infrastructure for the scheduled runs, not part of the project. The agents never change this folder.

`run-lock.sh` makes sure only one run per role works at a time (the comments in the script explain how). The main agent uses the branch `claude/run-lock`, the explorer, with `RUN_LOCK_NAME=explore`, the branch `claude/run-lock-explore`.
