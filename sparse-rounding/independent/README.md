# Independent controls

Run from the project root with CPython 3.12 or later:

```sh
python -B independent/pairwise_controls.py
python -B independent/release_controls.py
python -B independent/orientation_controls.py
```

The output is recorded in the corresponding result logs. These controls use
only the standard library. The pairwise endpoint selection chooses the smallest
allowed movement and is independent of the release convention. Direct interval
enumeration verifies the faster first/last-touch sweep, including strict bounds.
The release cross-check imports the published implementation and checks all
three strategies against the separate physical and interval controls. The
orientation checker compares vertex-subset Hall conditions to exhaustive
endpoint assignments on small graphs.
