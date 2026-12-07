Reads molecular transition data from the Cologne Database for Molecular Spectroscopy ([CDMS](https://cdms.astro.uni-koeln.de/)) catalogue
to determine the radiative lifetimes of the various states involved in the transitions.
The data must be obtained in the proper format by using the [search and conversion form](https://cdms.astro.uni-koeln.de/cgi-bin/cdmssearch).
**The user should ask for A values with the intensities being given as log values.**
Units can be requested in GHz (will actually be in MHz) or inverse centimeters.

For now, this only works for one molecule per file and only for asymmetric top molecules (see the [CDMS general](https://cdms.astro.uni-koeln.de/classic/general) documentation for more details on the quantum number format QNFMT):

| QNFMT    | quantum numbers      |                                                      |
| -------- | -------------------- | ---------------------------------------------------- |
| `23*6`   | `N Ka Kc J Itot F`   | hyperfine structure                                  |
| `303`    | `N Ka Kc`            | no hyperfine structure                               |
| `1404`   | `N Ka Kc v`          | no hyperfine structure, only lines with v=0 are kept |

For data with hyperfine structure, two sets of output data are produced.
The first set contains the lifetimes for the states with the quantum number F,
the second does a statistical average over F.
For data without hyperfine structure, there is only one set.

The catalogue only gives the degeneracy of the upper state of each line.
Without hyperfine structure, a state that is never an upper state (e.g., the ground state) gets the degeneracy w(2N+1), where the spin weight w = g/(2N+1) is taken from the upper states with the same parities of Ka and Kc.
If there is no such state, then it gets 2N+1 and a warning is written to stderr.

Docs available [here](https://banana-bred.github.io/CDMSreader/).

## Todo:
- [ ] Add more state types, generalize the types module
- [ ] Organize the types module into submodules for better clarity
- [ ] Add other state types corresponding to different Qs
- [ ] Add the ability to work with different isotopologues/molecules at once so that we can just use one file

## Determining the lifetimes of excited states.
Atoms and molecules can be found in excited states in various media, but these excited states have finite lifetimes because they spontaneously decay to lower-lying states.
The ground state is only stable because there is no lower state to which the system could decay on its own.
When an atom/molecule spontaneously decays, it emits radiation as a way of cooling, so to speak.
The Einstein A coefficients $$A_{u\to l}$$ describe the probability per unit time that the atom/molecule in level u will spontaneously decay to level l, emitting a photon of frequency ν.
The probability per unit time that the system decays into any of the available lower states is just given by the sum of the Einstein A coefficients for transitions starting from that state:
$$A_u = \sum\limits_l A_{u\to l}.$$
We can then take the inverse of this to get the average lifetime of a specific state, $$\tau_u = 1/A_u$$.

The CDMS [search and conversion form](https://cdms.astro.uni-koeln.de/cgi-bin/cdmssearch) already does the work of determining the Einstein A coefficients.
This code just reads several transitions, determines which states are involved, and then just adds the Einstein A coefficients for the corresponding state to determine the lifetimes.
You can add headers to the file or stream containing the transitions so long as they're commented with `#`.
The format is very delicate, so make sure not to alter the transition lines.

**IMPORTANT NOTE**

States that are involved in transitions as lower states but never as upper states will not have an A coefficient, and will therefore have an infinite lifetime.
This may be because it's the ground state, but it might also just be because there are no transitions from that state in the provided input data.

## Installation
### Building with [fpm](https://fpm.fortran-lang.org/)
In the package directory, just run

    fpm build --profile release

to build the package.
The archive file 'libcdmsreader.a', several `.mod` files, and the program executable `cdmsreader` will be placed in the generated `build` subdirectory.
To install them somehwere, run

    fpm install --profile release --prefix /path/to/installation/directory

### Building without [fpm](https://fpm.fortran-lang.org/)
Just run the provided `compile` script.
The default Fortran compiler therein is `gfortran`.
The executable will be placed in `build/bin`.

## Usage
The program expects to read transitions from standard input or by reading a file.
You can feed it lines via input redirection
```sh
cdmsreader < transitions.dat > lifetimes.txt
```
which means that you can also pipe output to it, e.g.,
```sh
curl file/from/cdms | cdmsreader > lifetimes.txt
```

Alternatively, you can use it on multiple files,
```sh
cdmsreader file1 file2 file3
```
Each file gets treated on its own and its output starts with a `# file:` line.
