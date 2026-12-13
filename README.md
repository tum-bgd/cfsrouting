Cellular Free Space Routing
====================


This python package intends to provide certain functionalitites for constrained free space routing in a simple, clean and efficient implementation. 

- [Some Background (under construction)](docs/docs.md)
- [Alternative Path Examples with Simplification](docs/simplification.md)

# Install

Binary wheels are built by CI (see the *Wheels* workflow). To build from source you need a
C++17 compiler and the Boost Graph headers (`apt install libboost-graph-dev`, `brew install boost`,
or set `BOOST_ROOT`):

```
pip install .            # regular install
pip install -e ".[test]" # development install (same as `make`)
pytest                   # run the tests (same as `make test`)
```

The Python API is unchanged: `import cfsrouting as cfs`, then `cfs.graphFromBitmap(...)`,
`cfs.dijkstra(...)`, `cfs.getpath(...)` and so on.

# Play with it
Install the notebook extras and start Jupyter:
```
pip install -e ".[notebooks]"
jupyter notebook
```

# Example (see Simplification.ipynb)

[Simplification Example](docs/simplification.md)

Eight different ways of crossing this hall with obstacles.

![](docs/output_5_0.png)
![](docs/output_5_1.png)
![](docs/output_5_2.png)
![](docs/output_5_3.png)
![](docs/output_5_4.png)
![](docs/output_5_6.png)
![](docs/output_5_8.png)
