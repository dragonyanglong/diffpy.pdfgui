#!/usr/bin/env python
##############################################################################
#
# PDFgui            by DANSE Diffraction group
#                   Simon J. L. Billinge
#                   (c) 2006 trustees of the Michigan State University.
#                   All rights reserved.
#
# See AUTHORS.txt for a list of people who contributed.
# See LICENSE.txt for license information.
#
##############################################################################
"""Small wxPython compatibility helpers for PDFgui.

Keep this module narrow. PDFgui still uses the classic wxGlade-generated
layout; compatibility fixes here should preserve that layout across newer
wxPython releases without changing the GUI object model.
"""

import wx


def configure_wx_application():
    """Apply process-wide wx options before PDFgui windows are created."""
    if wx.Platform == "__WXMAC__":
        # wxPython 4.2 / wxWidgets 3.2 on macOS can place wx.Frame toolbars in
        # the native title bar. PDFgui's classic layout expects the toolbar in
        # the frame client area, above the AUI panes.
        wx.SystemOptions.SetOption("mac.toolbar.no-native", 1)
    return


def get_system_option_int(name, default=0):
    """Return a wx system option integer with a safe default."""
    if not wx.SystemOptions.HasOption(name):
        return default
    return wx.SystemOptions.GetOptionInt(name)


def pane_layout_snapshot(frame):
    """Return key AUI pane attributes for GUI layout smoke tests."""
    snapshot = {}
    for name in ("treeCtrlMain", "plotPanel", "outputPanel", "welcome"):
        pane = frame.auiManager.GetPane(name)
        snapshot[name] = {
            "shown": pane.IsShown(),
            "caption": pane.caption,
            "direction": pane.dock_direction,
            "best_size": tuple(pane.best_size.Get()),
            "min_size": tuple(pane.min_size.Get()),
        }
    return snapshot


configure_wx_application()

# End of file
