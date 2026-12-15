# Results

The scripts under `experiments/` write their logs and `.mat` files here.

Nothing is shipped in this folder: the logs of the runs behind the paper were
produced by clock-seeded generators and cannot be reproduced, so publishing
them as reference output would invite a comparison that cannot succeed. See
`docs/REPRODUCING.md` for what a replication should and should not match.

If you want a reference to diff against, run

```matlab
setup_path
run_published_n2
```

which depends on no random draw and must give the published gaps on any
machine.
