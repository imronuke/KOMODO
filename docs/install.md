---
title: Quick Install Guide
theme: _config.yml
filename: install
---

# Building from source codes
KOMODO is built with [CMake](https://cmake.org). You need:

- a Fortran compiler (gfortran),
- CMake 3.15 or newer,
- the HDF5 library with Fortran bindings, for the optional [`%HDF5`](https://imronuke.github.io/KOMODO/hdf5) output. HDF5 support is on by default; you can turn it off when building (see [Build options](#build-options)).

## Building in Ubuntu or other GNU-Linux based OS
Install the compiler, CMake, and HDF5. In Ubuntu:

```
sudo apt install gfortran cmake libhdf5-dev
```

Then download the [KOMODO zip files](https://github.com/imronuke/KOMODO/archive/master.zip) and extract them, or clone the repository (you need git for this):

```
git clone https://github.com/imronuke/KOMODO.git
```

Go to the KOMODO folder and build:

```
cd KOMODO
cmake -S . -B build
cmake --build build
```

This creates the executable `build/komodo`. To copy it to `/usr/local/bin` so you can run `komodo` from any folder:

```
sudo cmake --install build
```

To install somewhere else, for example `~/.local/bin` without admin privileges, use `cmake --install build --prefix ~/.local`.

Now you can test KOMODO with the example inputs in the [smpl](https://github.com/imronuke/KOMODO/tree/master/smpl) folder. Run KOMODO with

```
komodo [INPUT_FILE_PATH_NAME]
```

for example, to run the [`IAEA3Ds`](https://github.com/imronuke/KOMODO/blob/master/smpl/static/IAEA3Ds) input:

```
komodo smpl/static/IAEA3Ds
```

(or `./build/komodo smpl/static/IAEA3Ds` if you did not install it). If you see `KOMODO EXIT NORMALLY` at the end of the terminal output, congratulations! You have successfully built KOMODO.

To rebuild after updating the source codes (for example after `git pull`), run `cmake --build build` again, followed by `sudo cmake --install build` if you installed KOMODO.

## Building in Mac OS
Install the compiler, CMake, and HDF5, for example with [Homebrew](https://brew.sh) (the `gcc` package provides gfortran):

```
brew install gcc cmake hdf5
```

The rest of the steps are the same as in Ubuntu.

## Building in Windows
The recommended way is the Windows Subsystem for Linux (WSL). Install Ubuntu from the Microsoft Store, open the Ubuntu app, and follow the steps for Ubuntu above.

## Build options
Options are passed with `-D` when configuring:

| Option | Default | Description |
| --- | --- | --- |
| `HDF5_OUTPUT` | `ON` | Enable the [`%HDF5`](https://imronuke.github.io/KOMODO/hdf5) output card. Use `-DHDF5_OUTPUT=OFF` to build without the HDF5 library |
| `DEBUG` | `OFF` | Build with debugging flags (backtrace, bounds checking, floating-point traps) |
| `GPU` | `OFF` | Build with OpenACC for GPUs using the NVIDIA `nvfortran` compiler |

For example, to build without HDF5:

```
cmake -S . -B build -DHDF5_OUTPUT=OFF
cmake --build build
```

To change `HDF5_OUTPUT` or `DEBUG`, run the `cmake -S . -B build ...` command again with the new value and rebuild. To switch `GPU` on or off, delete the `build` folder first (`rm -rf build`), because CMake keeps the compiler chosen at the first configuration.
