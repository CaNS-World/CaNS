# How to visualize the output binary files from *CaNS*

In addition to the field files for visualization, *CaNS* now generates a log file that contains information about the saved data (see `out2d.h90` and `out3d.h90` for more details); this new approach uses that log file to generate the corresponding visualization metadata.

The steps are as follows:

1. After the simulation has run, copy the contents of `utils/visualize_fields/gen_xdmf_easy/write_xdmf.py` to the simulation `data` folder;
2. Run the file with `python write_xdmf.py`.
3. Load the generated Xdmf (`*.xmf`) file using ParaView/VisIt or other visualization software.

## Example: how to visualize the default binary output

### 3D fields

When running the script `write_xdmf.py` we get the following prompts:

~~~
 $ python write_xdmf.py
 Name of the log file written by CaNS [log_visu_3d.out]:
 Name to be appended to the grid files to prevent overwriting []:
 Name of the output file [viewfld_DNS.xmf]:
~~~

* The first value is the name of the file that logged the saved data;
* The second is a name to append to the grid files that are generated, which should change for different log files to prevent conflicts;
* The third is the name of the visualization file.

By pressing <kbd>Enter</kbd> three times, the default values in the square brackets are assumed by the script; these correspond to the default steps required for visualizing 3D field data.

### 2D fields

With one grid cell in the homogeneous direction, the full-field output is already a 2D plane: use `log_visu_3d.out` or visualize the checkpoints. The default slice in `out2d.h90` is normal to Y, so it gives a line when X or Z is homogeneous; edit `inorm` and `islice` to change its orientation.

The procedure for visualizing 2D field data that is saved by *CaNS* in `out2d.h90` is exactly the same; it is just that the correct log file should be selected. *CaNS* saves by default field data in a plane of constant `y=ly/2`, and logs the saves to a file named `log_visu_2d_slice_1.out`. If more planes are saved, the user should make sure that one log file per plane is saved by *CaNS* (e.g. if another plane is saved, the log file written in `out2d.h90` could be named `log_visu_2d_slice_2.out`); see `out2d.h90` for more details. The corresponding steps to generate the Xdmf file would be, for instance:

~~~
 $ python write_xdmf.py
 Name of the log file written by CaNS [log_visu_3d.out]: log_visu_2d_slice_1.out
 Name to be appended to the grid files to prevent overwriting []: 2d
 Name of the output file [viewfld_DNS.xmf]: viewfld_DNS_2d.xmf
~~~

### Checkpoint files

A similar script also located in `utils/visualize_fields/gen_xdmf_easy`, named `write_xdmf_restart.py`, can be used to generate metadata that allows to visualize the field data contained in all saved checkpoint files:

~~~
 $ python write_xdmf_restart.py
 Name of the pattern of the restart files to be visualized [fld?*.bin]:
 Name of the grid binary file [grid.bin]:
 Names of stored variables [VEX VEY VEZ PRE]:
 Name to be appended to the grid files to prevent overwriting [_fld]:
 Name of the output file [viewfld_DNS.xmf]:
~~~

## HDF5 and ADIOS2 outputs

Similar helper scripts are available for the other supported I/O backends under `utils/visualize_fields/gen_xdmf_easy`.

### HDF5

For HDF5 visualization outputs, use:

* `write_xdmf_hdf5.py` for 2D/3D field outputs
* `write_xdmf_restart_hdf5.py` for checkpoint files

These scripts generate `Xdmf` files in the same spirit as the raw-binary workflow above, but using the HDF5 outputs.

### ADIOS2

For ADIOS2 visualization outputs, use:

* `gen_vtk_adios2.py` for 2D/3D field outputs
* `gen_vtk_restart_adios2.py` for checkpoint files

These scripts generate a `vtk.xml` descriptor inside each `.bp` directory, which can then be opened directly in ParaView/VTK-aware tools.

## In situ visualization with ParaView Catalyst

Instead of (or in addition to) saving data for post-processing, *CaNS* can send profiles, planar slices and 3D field data to [ParaView Catalyst](https://catalyst-in-situ.readthedocs.io), and visualize them while the simulation runs. This works next to any of the I/O backends above, and the data is controlled in the same way as the field output:

* the data that is sent is set in `out1d_catalyst.h90`, `out2d_catalyst.h90` and `out3d_catalyst.h90`, the Catalyst counterparts of `out1d.h90`, `out2d.h90` and `out3d.h90`: each call of `catalyst_visu_1d`, `catalyst_visu_2d` or `catalyst_visu_3d` sends one field, as a profile averaged over two directions, a plane, or a structured subset of the domain. The fields with the same *channel* name are grouped on the same mesh, so they should be defined at the same points; by default, the channels are `profile_zc` and `profile_zf` (profiles along `zc_g` and `zf_g`), `slice_1` (the plane of constant `y=ly/2`) and `field` (the whole domain);
* Catalyst is enabled at runtime with `is_use_catalyst = T` in the `&io` namelist, and the data is sent every `icatalyst` time steps or `tcatalyst` time units, independently of the frequency of the file output (see `docs/INFO_INPUT.md`); this requires a build with `USE_CATALYST=1` (see `docs/INFO_COMPILING.md`).

All the data is sent at each call of the Catalyst pipeline, since the channels used by the Catalyst scripts must be available from the first call onwards; remove the calls for the data that is not needed, especially in `out3d_catalyst.h90`, as 3D field data is copied at every call. A script can also process its data less often than it is sent, e.g., with `png.Trigger.Frequency = 10` for an extractor `png`.

Each task sends its own part of the data, so the data is never gathered on a single task (except for the profiles, which task 0 sends). In a Catalyst script, a channel is accessed as a producer with the channel name, and the fields are point data. Note that the scripts run on every task, and that data queries (e.g., the range of a field) only see the part of the data of the task; the example scripts show how to reduce the range of a field over all tasks, so that all parts of the data are colored consistently.

The steps are as follows:

1. Copy the example scripts in `utils/visualize_fields/catalyst/` that are needed to the run directory, list them in `catalyst_script`, and adapt them as desired (e.g., the field shown, or the camera orientation if the slice in `out2d_catalyst.h90` is changed). Every time they run, the scripts save to `data/catalyst/` an image of:
   * `catalyst_1d.py`: the profiles of `Velocity_X` and `Velocity_Y` in channel `profile_zc`;
   * `catalyst_2d.py`: `Velocity_X` in channel `slice_1`;
   * `catalyst_3d.py`: `Velocity_X` in channel `field`, on the boundaries of the domain;
2. Select the ParaView implementation of Catalyst with the following environment variables (otherwise, Catalyst uses a stub implementation that does nothing):
   ```shell
   export CATALYST_IMPLEMENTATION_NAME=paraview
   export CATALYST_IMPLEMENTATION_PATHS=[PARAVIEW_PREFIX]/lib/catalyst
   ```
3. Run *CaNS* as usual.

For live visualization, set `catalyst_args = '--live'` in the `&io` namelist, start the ParaView GUI, and choose *Catalyst > Connect...* before running the simulation. This passes the argument `--live` to the Catalyst scripts, and the example scripts then enable Catalyst Live; another script can do the same with:

More generally, each entry of `catalyst_args` is one argument: e.g., with `catalyst_args = '--live', '--field', 'Velocity_Y'`, every script receives `['--live', '--field', 'Velocity_Y']` from `catalyst.get_args()` (or an empty list if `catalyst_args` is not set). Since all scripts receive the same arguments, each script should ignore the arguments it does not know, e.g., by using `parse_known_args` from `argparse`.

When several scripts enable Catalyst Live, only one of them connects to the ParaView GUI, but the GUI still shows the pipelines of all the scripts because they share the ParaView session.

Tip: when Catalyst runs with the stub implementation and the environment variable `CATALYST_DATA_DUMP_DIRECTORY` is set to an existing directory, the data sent by *CaNS* is saved there, and it can be later replayed with ParaView using the `catalyst_replay` tool.
