# PELLET
## ORNL implementation of the PELLET model

PELLET uses 0D ablation models to calculate the pellet ablation rate, and can track the pellet path up to 3D. 

## STRUCTURE

```
Pellets/
|--- CMakeLists.txt
|--- CMakePresets.json
|--- CMakeUserPresets.json.example
|--- documentation/
|--- src/
|    |--- CMakeLists.txt
|    |___ *.f90
```

## DEPENDENCIES

PELLET requires gfortran and NetCDF. 

### macOS

Using a package manager like [Homebrew](https://brew.sh) is usually the easiest way. Once installed, run

```
brew install gfortran netcdf
```

For Macs with an Intel chip, brew's preferred install location is `/usr/local`. For Apple Silicon macs, it's `/opt/homebrew`.

### Debian based *nix flavours

```
sudo apt install gfortran netcdf
```

This method will likely require root access. If you don't have it, you might have to download and build from source.

## BUILD

To build using CMake, copy `CMakeUserPresets.json.example` to `CMakeUserPresets.json`, update the `CMAKE_PREFIX_PATH` and run from the top directory,

```
cmake --preset build
cmake --build build
```

which puts executable `xpellet` in the build directory.

## TEST

After building, run the minimal test suite from the top directory:

```
ctest --test-dir build --output-on-failure
```

The tests use the self-contained analytic example and do not require experimental
data or a GEQDSK file.

> [!NOTE]
> The presets file is just a simple example...

## AI-assisted development

### Maintainer-authored code

Currently maintained by [@rhealbarnett](https://github.com/rhealbarnett).

To the best of the maintainer’s knowledge, source code in the `master` branch through commit `d262f42` was written without assistance from AI. 
Development on the following list of branches was done with assistance from OpenAI Codex/ChatGPT:

- `develop`
- `chore/add-debug-logging`
- `chore/cleanup-old-prints`
- `chore/reintroduce-python-tools`
- `chore/update-cmake`
- `docs/add-doxygen`
- `feature/eqdsk-ajax-surfaces`
- `feature/include-gradb-drifts`
- `feature/netcdf-output-writer`
- `test/analytic-example`

AI was used for e.g., implementation suggestions, refactoring, tests, documentation, and debugging. 
All AI-assisted changes were reviewed, adapted, and tested by the repository maintainer, who remains responsible for the resulting code.

### Other contributions and branches

This statement does not make claims about unmerged branches, forks, or commits authored by other contributors. 
Individual contributors are responsible for disclosing when and where material was generated with AI-assistance.
