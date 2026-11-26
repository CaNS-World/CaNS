# -
#
# SPDX-FileCopyrightText: Pedro Costa and the CaNS contributors
# SPDX-License-Identifier: MIT
#
# -
#
# ParaView Catalyst pipeline for the planar slices that CaNS sends in situ (see `src/out2d_catalyst.h90`);
# it renders one field of channel `slice_1` and saves an image under `data/catalyst/` every time it runs
#
# to use it, copy this file to the run directory and set `is_use_catalyst = T` in the `&io` namelist
#
from paraview.simple import *
from paraview import catalyst
from vtkmodules.vtkCommonCore import vtkDoubleArray
from vtkmodules.vtkParallelCore import vtkCommunicator, vtkMultiProcessController
#
# input: the registration name must match the channel name used in `out2d_catalyst.h90`
#
slice_1 = TrivialProducer(registrationName='slice_1')
field = 'Velocity_X'
#
# render view; the default slice is normal to y, so the camera looks along y
#
view = CreateView('RenderView')
view.ViewSize = [1280, 720]
view.CameraPosition = [0., -1., 0.]
view.CameraFocalPoint = [0., 0., 0.]
view.CameraViewUp = [0., 0., 1.]
#
display = Show(slice_1, view)
display.Representation = 'Surface'
display.ColorArrayName = ['POINTS', field]
lut = GetColorTransferFunction(field)
lut.AutomaticRescaleRangeMode = 'Never'
display.LookupTable = lut
display.SetScalarBarVisibility(view, True)
#
# extractor: one image per call of the pipeline
#
png = CreateExtractor('PNG', view, registrationName='PNG')
png.Trigger = 'TimeStep'
png.Writer.FileName = 'slice_1_{timestep:07d}.png'
png.Writer.ImageResolution = [1280, 720]
#
options = catalyst.Options()
options.ExtractsOutputDirectory = 'data/catalyst'
options.GlobalTrigger = 'TimeStep'
#
# live visualization in the ParaView GUI (Catalyst > Connect...), if `catalyst_live = T` in the `&io` namelist
#
if '--live' in catalyst.get_args():
    options.EnableCatalystLive = 1
    options.CatalystLiveTrigger = 'TimeStep'

def global_range(source, array):
    #
    # range of a point array over all tasks; in situ, each task only sees its own part of the data,
    # so the range must be reduced for all tasks to use the same color map
    #
    try:
        rmin, rmax = source.PointData[array].GetRange()
    except (KeyError, AttributeError):
        rmin, rmax = float('inf'), float('-inf')
    send, recv = vtkDoubleArray(), vtkDoubleArray()
    send.SetNumberOfTuples(2)
    recv.SetNumberOfTuples(2)
    send.SetValue(0, rmin)
    send.SetValue(1, -rmax)
    vtkMultiProcessController.GetGlobalController().AllReduce(send, recv, vtkCommunicator.MIN_OP)
    return recv.GetValue(0), -recv.GetValue(1)

def catalyst_execute(info):
    #
    # fit the camera and the color range to the current data
    #
    ResetCamera(view)
    lut.RescaleTransferFunction(*global_range(slice_1, field))
