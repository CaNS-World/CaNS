# -
#
# SPDX-FileCopyrightText: Pedro Costa and the CaNS contributors
# SPDX-License-Identifier: MIT
#
# -
#
# ParaView Catalyst pipeline for the profiles that CaNS sends in situ (see `src/out1d_catalyst.h90`);
# it plots the profiles of channel `profile_zc` and saves an image under `data/catalyst/` every time it runs
#
# to use it, copy this file to the run directory and add it to `catalyst_script` in the `&io` namelist
#
import argparse
from paraview.simple import *
from paraview import catalyst
#
# arguments: the entries of `catalyst_args` in the `&io` namelist.
# Unknown arguments are ignored, since all scripts get the same arguments.
#
parser = argparse.ArgumentParser(prog=__name__)
parser.add_argument('--live', action='store_true',
                    help='live visualization in the ParaView GUI (Catalyst > Connect...)')
args, _ = parser.parse_known_args(catalyst.get_args())
#
# input: the registration name must match the channel name used in `out1d_catalyst.h90`
#
profile_zc = TrivialProducer(registrationName='profile_zc')
#
# line chart of the profiles against their coordinate, stored in array `z`
#
z = Calculator(registrationName='z', Input=profile_zc)
z.ResultArrayName = 'z'
z.Function = 'coordsX'
#
chart = CreateView('XYChartView')
chart.ViewSize = [1024, 768]
chart.BottomAxisTitle = 'z'
display = Show(z, chart, 'XYChartRepresentation')
display.UseIndexForXAxis = 0
display.XArrayName = 'z'
display.SeriesVisibility = ['Velocity_X', 'Velocity_Y']
display.SeriesColor = ['Velocity_X', '0.89', '0.10', '0.11', 'Velocity_Y', '0.22', '0.49', '0.72']
#
# extractor: one image per call of the pipeline
#
png = CreateExtractor('PNG', chart, registrationName='PNG')
png.Trigger = 'TimeStep'
png.Writer.FileName = 'profile_zc_{timestep:07d}.png'
png.Writer.ImageResolution = [1024, 768]
#
options = catalyst.Options()
options.ExtractsOutputDirectory = 'data/catalyst'
options.GlobalTrigger = 'TimeStep'
#
# live visualization in the ParaView GUI (Catalyst > Connect...), with `--live` in `catalyst_args`
#
if args.live:
    options.EnableCatalystLive = 1
    options.CatalystLiveTrigger = 'TimeStep'
