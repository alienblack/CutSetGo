# CutSetGo

PACE 2026 lower-bound solver for rooted agreement forests.

The submitted executable is:

```sh
./lowerbound_submit
```

Run it with a PACE instance on standard input:

```sh
./lowerbound_submit < instance.txt > answer.txt
```

Build the static Linux submit binary with:

```sh
make lowerbound_submit
```

The repository vendors the Whidden rSPR code used by
`src/whidden/whidden_bridge.cpp` under `third_party/whidden`.

The project is released under the MIT License. The vendored Whidden code keeps
its own license text under `third_party/whidden/gpl.txt`.
