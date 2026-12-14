# -*- coding: utf-8 -*-
u"""
GUI: transformations
--------------------

Experimental 1D signals
~~~~~~~~~~~~~~~~~~~~~~~

The first three transformation nodes use the same transformation widget.
Its sole purpose is to highlight monochromator glitches in the current
transformation node, as well as in the µd(E) and χ(k) nodes.

.. autoclass:: CurWidget

.. autoclass:: HERFDWidget

Absorption coefficient µd(E)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. autoclass:: MuWidget

EXAFS function χ(k)
~~~~~~~~~~~~~~~~~~~

.. autoclass:: ChiWidget

Fourier-transformed EXAFS function χ(r)
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

.. autoclass:: FTWidget

"""

__author__ = "Konstantin Klementiev"
__date__ = "7 Nov 2026"

import numpy as np

from silx.gui import qt, icons
from scipy.interpolate import interp1d
from scipy import ndimage
from functools import partial

import sys; sys.path.append('..')  # analysis:ignore
from parseq.core import singletons as csi
from parseq.core.logger import syslogger
from parseq.gui.dataRebin import DataRebinWidget
from parseq.gui.roi import (AutoRangeWidget, SplitRangeWidget, RoiWidget,
                            PointRoiWidget)
import parseq.gui.gcommons as gco
from parseq.gui.gdeconvolution import DeconvolutionGroupBox
try:
    from parseq.gui.glitches import GlitchPanel, clearGlitches, \
        replotGlitches, replotGlitchesConverted
except ImportError as e:
    print(e)
    print('Upgrade ParSeq from GitHub to have glitch marks.')
import parseq.utils.glitch as ug

# from parseq.core import commons as cco
from parseq.gui.propWidget import PropWidget
from parseq.utils import ft as uft
from parseq.third_party import XAFSmass, xrt

from . import XAS_transforms as xtr


class RangeWidgetE0(AutoRangeWidget):
    'fractionMin, fractionMax of range [eMin, eMax]'

    def convert(self, direction, vmin, vmax):
        if len(csi.selectedItems) == 0:
            return
        data = csi.selectedItems[0]
        try:
            if len(data.e) == 0:
                return
        except (TypeError, AttributeError):
            return
        dE = data.e[-1] - data.e[0]
        if direction == 1:  # from vidget values to roi limits
            amin, amax = [data.e[0] + dE*v for v in (vmin, vmax)]
        elif direction == -1:  # from roi limits to vidget
            amin, amax = [(v - data.e[0]) / dE for v in (vmin, vmax)]
            if not (0 <= amin <= 1):
                amin = 0
            if not (0 <= amax <= 1):
                amax = 1
            if amin > amax:
                amin, amax = amax, amin
        return amin, amax


class RangeWidgetPre(AutoRangeWidget):
    'fractionMin, fractionMax of range [eMin, E0]'

    def convert(self, direction, vmin, vmax):
        if len(csi.selectedItems) == 0:
            return
        data = csi.selectedItems[0]
        if not (hasattr(data, 'e') and hasattr(data, 'e0')):
            return
        dE0 = data.e0 - data.e[0]
        if direction == 1:  # from vidget values to roi limits
            amin, amax = [data.e[0] + dE0*v for v in (vmin, vmax)]
        elif direction == -1:  # from roi limits to vidget
            amin, amax = [(v - data.e[0]) / dE0 for v in (vmin, vmax)]
            if not (0 <= amin <= 1):
                amin = 0
            if not (0 <= amax <= 1):
                amax = 1
            if amin > amax:
                amin, amax = amax, amin
        return amin, amax


class RangeWidgetPost(AutoRangeWidget):
    'min+E0, max+E0 (eV)', 'post-edge'

    def convert(self, direction, vmin, vmax):
        if len(csi.selectedItems) == 0:
            return
        data = csi.selectedItems[0]
        if not (hasattr(data, 'e') and hasattr(data, 'e0')):
            return
        if direction == 1:  # from vidget values to roi limits
            amin, amax = [data.e0 + v for v in (vmin, vmax)]
        elif direction == -1:  # from roi limits to vidget
            amin, amax = [v - data.e0 for v in (vmin, vmax)]
            if amin < 0:
                amin = 0
            if amin > amax:
                amin, amax = amax, amin
        return amin, amax


class RangeWidgetFTWidthAndMin(SplitRangeWidget):
    plotFactor = 0.98

    def convert(self, direction, vmin, vmax):
        if len(csi.selectedItems) == 0:
            return
        data = csi.selectedItems[0]
        dtparams = data.transformParams
        kmin, kmax = dtparams['krange']
        if not kmax:
            kmax = dtparams['datakmax']
        ymax = self.plot.getYAxis().getLimits()[1] * self.plotFactor
        if direction == 1:  # from spinbox values to roi limits
            if vmin > (kmax - kmin)*0.5:
                vmin = (kmax - kmin)*0.5
                self.minSpinBox.setValue(vmin)
            amin = vmin + kmin if vmin else kmin
            amax = vmax*ymax if vmax else ymax
        elif direction == -1:  # from roi limits to spinbox values
            needMove = False

            amin = vmin - kmin if vmin else 0
            if amin < self.minSpinBox.minimum():
                amin = self.minSpinBox.minimum()
                needMove = True
            if amin > (kmax - kmin)*0.5:
                amin = (kmax - kmin)*0.5
                needMove = True
            if amin > self.minSpinBox.maximum():
                amin = self.minSpinBox.maximum()
                needMove = True

            amax = vmax/ymax if vmax else 1/ymax
            if amax < self.maxSpinBox.minimum():
                amax = self.maxSpinBox.minimum()
                needMove = True
            if amax > self.maxSpinBox.maximum():
                amax = self.maxSpinBox.maximum()
                needMove = True

            if needMove:
                rmin, rmax = self.convert(1, amin, amax)
                self.roi.setPosition((rmin, rmax))

        return amin, amax


class CurWidget(PropWidget):
    r"""
    This widget provides a single tool -- a panel for highlighting
    monochromator glitches across several transformation nodes. It is not a
    part of any transformation and serves purely for visual diagnostics.

    Glitch detection is based on ``scipy.signal.find_peaks()``. Refer to the
    tooltips of the two associated parameters for details.

    .. note::
       Glitch detection operates on a single data item only -- the first one
       among any selected items.

    .. note::
       Glitch detection is static and does not update automatically when the
       data selection changes. Updates must be triggered manually by
       re-enabling the "mark glitches" checkbox.

    .. tabs::

       .. tab:: Currents
          +---------+
          |  |cur|  |
          +---------+

       .. tab:: µd(E)
          +---------+
          |  |mue|  |
          +---------+

       .. tab:: χ(k)
          +---------+
          |  |chi|  |
          +---------+

    .. |cur| imagezoom:: _images/glitch-0-cur.png
       :align: center
       :scale: 75%
    .. |mue| imagezoom:: _images/glitch-1-mu.png
       :align: center
       :scale: 75%
    .. |chi| imagezoom:: _images/glitch-2-chi.png
       :align: center
       :scale: 75%

    """

    def __init__(self, parent=None, node=None):
        super().__init__(parent, node)
        layout = qt.QVBoxLayout()
        self.glitchPanel = GlitchPanel(self)
        self.glitchPanel.peakSettings = dict(
            sign=-1, prominence=0.3, width=0, rel_height=0.75)
        self.glitchPanel.propCleared.connect(self.clearGlitches)
        self.glitchPanel.propChanged.connect(self.updateGlitches)
        label = qt.QLabel('<i>These glitch regions are also'
                          '<br>visible in µd(E) and χ(k) nodes</i>')
        self.glitchPanel.layout().addWidget(label, 3, 0)

        layout.addWidget(self.glitchPanel)
        layout.addStretch()
        self.setLayout(layout)

    def clearGlitches(self):
        for plot in [self.node.widget.plot, csi.nodes[u'µd'].widget.plot,
                     csi.nodes[u'χ(k)'].widget.plot]:
            clearGlitches(plot)

    def updateGlitches(self, peakSettings):
        if len(csi.selectedItems) == 0:
            return
        data = csi.selectedItems[0]
        if len(data.eraw) == 0:
            return
        peaks, props = ug.calc_glitches(peakSettings, data.eraw, data.i0)
        plot = self.node.widget.plot
        replotGlitches(plot, data.eraw, props)

        try:  # plotMu may not yet exist
            plotMu = csi.nodes[u'µd'].widget.plot
            replotGlitches(plotMu, data.eraw, props)
        except Exception:
            pass

        try:  # plotChi may not yet exist
            plotChi = csi.nodes[u'χ(k)'].widget.plot
            esp = ndimage.spline_filter(data.eraw)
            eleft = ndimage.map_coordinates(
                esp, [props["left_ips"]], order=1, prefilter=True)
            props["left_x"] = xtr.MakeChi.e_to_k(data, eleft)
            eright = ndimage.map_coordinates(
                esp, [props["right_ips"]], order=1, prefilter=True)
            props["right_x"] = xtr.MakeChi.e_to_k(data, eright)
            replotGlitchesConverted(plotChi, props)
        except Exception:
            pass


class HERFDWidget(PropWidget):
    r"""
    This widget controls the calculation of HERFD µ from a 2D data array in
    "scanning energy" versus "tangential detector axis" coordinates. It
    defines the parameters for two operations: level cutoff and integration
    within a region of interest (ROI).

    +-----------+
    | |2DHERFD| |
    +-----------+

    .. |2DHERFD| imagezoom:: _images/2D-HERFD.png
       :align: center

    Level cutoff
    ~~~~~~~~~~~~

    Applying a cutoff can be useful if a defective pixel appears within the
    ROI. The side histograms can assist in selecting an appropriate cutoff
    level.

    .. caution::

       Check the "max pixel" value calculated after applying the cutoff. It
       should be significantly lower than the cutoff value; otherwise, the
       cutoff may remove valid signal.

    Integration ROI
    ~~~~~~~~~~~~~~~

    Two types of ROIs are available: a vertical band (horizontal range) and a
    slanted band. The ROI can be defined interactively using the mouse in the
    2D plot or by editing the "geometry" field in the table. The current ROI
    can be removed via the context menu in the plot.

    The calculations are performed by :class:`.XAS_transforms.MakeHERFD`.
    """

    name = 'extract HERFD'

    def __init__(self, parent=None, node=None):
        super().__init__(parent, node)
        plot = self.node.widget.plot
        layout = qt.QVBoxLayout()

        cutoffPanel = qt.QGroupBox(self)
        cutoffPanel.setFlat(False)
        cutoffPanel.setTitle('pixel value cutoff')
        cutoffPanel.setCheckable(True)
        self.registerPropWidget(cutoffPanel, cutoffPanel.title(),
                                'cutoffNeeded', transformNames='make HERFD')
        layoutC = qt.QVBoxLayout()

        layoutL = qt.QHBoxLayout()
        cutoffLabel = qt.QLabel('cutoff')
        layoutL.addWidget(cutoffLabel)
        cutoff = qt.QSpinBox()
        cutoff.setToolTip(u'0 ≤ cutoff ≤ 1e8')
        cutoff.setMinimum(0)
        cutoff.setMaximum(int(1e8))
        cutoff.setSingleStep(100)
        self.registerPropWidget([cutoff, cutoffLabel], cutoffLabel.text(),
                                'cutoff', transformNames='make HERFD')
        layoutL.addWidget(cutoff)
        layoutC.addLayout(layoutL)

        layoutP = qt.QHBoxLayout()
        maxLabel = qt.QLabel('max pixel')
        layoutP.addWidget(maxLabel)
        maxValue = qt.QLabel()
        self.registerStatusLabel(maxValue, 'cutoffMaxBelow')
        layoutP.addWidget(maxValue)
        layoutC.addLayout(layoutP)

        cutoffPanel.setLayout(layoutC)
        self.registerPropGroup(
            cutoffPanel, [cutoff, cutoffPanel], 'cutoff properties')
        layout.addWidget(cutoffPanel)

        layoutH = qt.QHBoxLayout()
        healCB = qt.QCheckBox('heal missing frames')
        layoutH.addWidget(healCB)
        self.registerPropWidget(healCB, healCB.text(), 'healMissingFrames',
                                transformNames='make HERFD')
        healedLabel = qt.QLabel()
        self.registerStatusLabel(
            healedLabel, 'healedMissingFrames', hideEmpty=True)
        layoutH.addWidget(healedLabel)
        layout.addLayout(layoutH)

        roiPanel = qt.QGroupBox(self)
        roiPanel.setFlat(False)
        roiPanel.setTitle(u'HERFD ROI')
        layoutR = qt.QVBoxLayout()
        layoutR.setContentsMargins(0, 2, 2, 2)
        self.roiWidget = RoiWidget(
            self, plot, ['HorizontalRangeROI', 'BandROI'],
            fmt=['range: {0[0]:.0f}, {0[1]:.0f}', 'auto'])
        self.roiWidget.acceptButton.clicked.connect(self.acceptBand)
        self.registerPropWidget(
            [self.roiWidget.table, self.roiWidget.acceptButton],
            'HERFD roi', 'roiHERFD', transformNames='make HERFD')
        layoutR.addWidget(self.roiWidget)
        roiPanel.setLayout(layoutR)
        roiPanel.setSizePolicy(qt.QSizePolicy.Minimum, qt.QSizePolicy.Fixed)
        layout.addWidget(roiPanel)

        dispersionPanel = qt.QGroupBox(self)
        dispersionPanel.setFlat(False)
        dispersionPanel.setTitle('dispersion correction')
        dispersionPanel.setCheckable(True)
        self.registerPropWidget(
            dispersionPanel, dispersionPanel.title(), 'dispersionCorrection',
            transformNames='make HERFD')
        # dispersionPanel.toggled.connect(self.showRoiSkewWidget)
        layoutDC = qt.QVBoxLayout()
        # layoutTh = qt.QHBoxLayout()
        # self.dispersionKind0 = qt.QRadioButton(
        #     'by edge detection', dispersionPanel)
        # layoutTh.addWidget(self.dispersionKind0)
        # self.threshold = qt.QDoubleSpinBox()
        # self.threshold.setToolTip(u'0 < threshold < 1')
        # self.threshold.setMinimum(0.05)
        # self.threshold.setMaximum(0.95)
        # self.threshold.setSingleStep(0.01)
        # self.threshold.setDecimals(2)
        # self.threshold.setAccelerated(True)
        # self.dispersionKind0.toggled.connect(partial(
        #     self.enableSubControls, [self.threshold]))
        # self.registerPropWidget(
        #     self.threshold, 'dispersion correction threshold',
        #     'dispersionCorrectionThreshold', transformNames='make HERFD')
        # layoutTh.addWidget(self.threshold)
        # layoutDC.addLayout(layoutTh)
        # self.dispersionKind1 = qt.QRadioButton(
        #     'by dispersion line', dispersionPanel)
        # # self.dispersionKind1.toggled.connect(self.showRoiSkewWidget)
        # layoutDC.addWidget(self.dispersionKind1)

        self.theta2thetaPanel = qt.QGroupBox(self)
        self.theta2thetaPanel.setTitle('set dispersion line by θ-2θ band')
        layoutt2t = qt.QGridLayout()
        layoutt2t.setContentsMargins(10, 2, 2, 2)
        theta2thetaBeginLabel = qt.QLabel('begin')
        layoutt2t.addWidget(
            theta2thetaBeginLabel, 0, 0, alignment=qt.Qt.AlignRight)
        self.theta2thetaBeginEdit = qt.QLineEdit()
        self.theta2thetaBeginEdit.setMinimumWidth(40)
        self.theta2thetaBeginEdit.setSizePolicy(
            qt.QSizePolicy.Ignored, qt.QSizePolicy.Minimum)
        self.theta2thetaBeginEdit.setToolTip('tangPixel1, theta1')
        layoutt2t.addWidget(self.theta2thetaBeginEdit, 0, 1)
        theta2thetaEndLabel = qt.QLabel('end')
        layoutt2t.addWidget(
            theta2thetaEndLabel, 1, 0, alignment=qt.Qt.AlignRight)
        self.theta2thetaEndEdit = qt.QLineEdit()
        self.theta2thetaEndEdit.setMinimumWidth(40)
        self.theta2thetaEndEdit.setSizePolicy(
            qt.QSizePolicy.Ignored, qt.QSizePolicy.Minimum)
        self.theta2thetaEndEdit.setToolTip('tangPixel2, theta2')
        layoutt2t.addWidget(self.theta2thetaEndEdit, 1, 1)
        xtalLabel = qt.QLabel('analyzer')
        layoutt2t.addWidget(xtalLabel, 0, 2, alignment=qt.Qt.AlignHCenter)
        self.xtalEdit = qt.QLineEdit()
        self.xtalEdit.setFixedWidth(64)
        self.xtalEdit.setSizePolicy(
            qt.QSizePolicy.Minimum, qt.QSizePolicy.Expanding)
        self.xtalEdit.setToolTip('<i>e.g.</i> Si333 <i>or</i> Si10,10,0')
        layoutt2t.addWidget(self.xtalEdit, 0, 3)
        setBut = qt.QPushButton('Set')
        setBut.clicked.connect(self.calculateDispersion)
        setBut.setMinimumHeight(14)
        setBut.setSizePolicy(qt.QSizePolicy.Expanding, qt.QSizePolicy.Ignored)
        layoutt2t.addWidget(setBut, 1, 2, 1, 2)
        layoutDC.addWidget(self.theta2thetaPanel)
        # self.registerExclusivePropGroup(
        #     dispersionPanel, (self.dispersionKind0, self.dispersionKind1),
        #     dispersionPanel.title(), 'dispersionCorrectionKind',
        #     transformNames='make HERFD')
        layoutt2t.setColumnStretch(0, 0)
        layoutt2t.setColumnStretch(1, 100)
        self.theta2thetaPanel.setLayout(layoutt2t)
        self.theta2thetaPanel.setSizePolicy(
            qt.QSizePolicy.Minimum, qt.QSizePolicy.Fixed)

        self.roiSkewWidget = RoiWidget(
            self, plot, ['LineROI', 'VerticalLineROI'],
            ['dispersion line to plot', 'pivot line to plot'], roiMaxN=2,
            fmt=['begin: {0[0]:.1f}, {0[1]:.1f}\nend: {1[0]:.1f}, {1[1]:.1f}',
                 'pos: {0:.1f}'],
            color='#ffa07a')
        self.roiSkewWidget.acceptButton.setText('Accept dispersion line')
        self.roiSkewWidget.acceptButton.clicked.connect(self.acceptSkewBand)
        # self.dispersionKind1.toggled.connect(partial(
        #     self.enableSubControls,
        #     [self.roiSkewWidget, self.theta2thetaPanel]))
        self.registerPropWidget(
            [self.roiSkewWidget.table, self.roiSkewWidget.acceptButton],
            'dispersion line roi', 'roiDispersionLine',
            transformNames='make HERFD')
        layoutDC.addWidget(self.roiSkewWidget)

        pivotPanel = qt.QGroupBox(self)
        pivotPanel.setTitle('set pivot at')
        layoutp = qt.QVBoxLayout()
        layoutp.setContentsMargins(10, 2, 2, 2)
        self.pivotKind0 = qt.QRadioButton('highest count column', pivotPanel)
        layoutp.addWidget(self.pivotKind0)
        self.pivotKind1 = qt.QRadioButton('center of mass', pivotPanel)
        layoutp.addWidget(self.pivotKind1)
        self.pivotKind2 = qt.QRadioButton('center of HERFD ROI', pivotPanel)
        layoutp.addWidget(self.pivotKind2)
        self.pivotKind3 = qt.QRadioButton('manual vline', pivotPanel)
        layoutp.addWidget(self.pivotKind3)
        pivotPanel.setLayout(layoutp)
        layoutDC.addWidget(pivotPanel)
        self.registerExclusivePropGroup(
            pivotPanel, (self.pivotKind0, self.pivotKind1, self.pivotKind2,
                         self.pivotKind3),
            pivotPanel.title(), 'roiDispersionPivot',
            transformNames='make HERFD')
        self.roiSkewWidget.roiManager.sigRoiChanged.connect(self.enablePivots)

        dispersionApplyCB = qt.QCheckBox("apply dispersion correction")
        self.registerPropWidget(
            dispersionApplyCB, dispersionApplyCB.text(),
            'dispersionCorrectionApply', transformNames='make HERFD')
        layoutDC.addWidget(dispersionApplyCB)
        dispersionPanel.setLayout(layoutDC)
        self.registerPropGroup(
            dispersionPanel,
            # [self.threshold, self.dispersionKind0, self.dispersionKind1,
            [dispersionApplyCB, self.roiSkewWidget],
            'dispersion correction properties')

        layout.addWidget(dispersionPanel)
        dispersionPanel.setSizePolicy(
            qt.QSizePolicy.Minimum, qt.QSizePolicy.Fixed)

        layout.addStretch()
        self.setLayout(layout)

    def enablePivots(self):
        rois = self.roiSkewWidget.roiManager.getRois()  # roi objects
        roiClasses = [roi.__class__.__name__ for roi in rois]
        foundVLine = 'VerticalLineROI' in roiClasses
        self.pivotKind3.setEnabled(foundVLine)
        if not foundVLine and self.pivotKind3.isChecked():
            self.pivotKind0.setEnabled(True)

    def acceptBand(self):
        self.roiWidget.syncRoi()
        curRoi = self.roiWidget.getCurrentRoi()
        self.updateProp('roiHERFD', curRoi)
        for data in csi.selectedItems:
            data.transformParams['roiHERFD']['use'] = True
        # nextWidget = csi.nodes[u'µd'].widget.transformWidgets[0]
        # nextWidget.setUIFromData()

    def calculateDispersion(self):
        if xrt.rm is None:
            txt = "Install xrt by `pip install xrt\n`"\
                "or put xrt near parseq (xrt and parseq in the same folder)."
            msg = qt.QMessageBox()
            msg.setIcon(qt.QMessageBox.Critical)
            msg.critical(self, "This function needs xrt", txt)
            return

        reflexStr = self.xtalEdit.text()
        if not xrt.validate_reflex(reflexStr):
            txt = "Provide a proper crystal reflex, \n" \
                "e.g. Si333 or Si10,10,0 or Ge753"
            msg = qt.QMessageBox()
            msg.setIcon(qt.QMessageBox.Critical)
            msg.critical(self, "Unknown analyzer crystal", txt)
            return

        if len(csi.selectedItems) == 0:
            return
        data = csi.selectedItems[0]
        dtparams = data.transformParams

        try:
            str1 = self.theta2thetaBeginEdit.text()
            begin = tuple(map(float, str1.split(',')))
            str2 = self.theta2thetaEndEdit.text()
            end = tuple(map(float, str2.split(',')))

            eb = xrt.get_reflex_energy(reflexStr, begin[1])
            ee = xrt.get_reflex_energy(reflexStr, end[1])

            k = (ee - eb) / (end[0] - begin[0])
            rois = dtparams['roiDispersionLine']
            for roi in rois:  # 'LineROI', optionally 'VerticalLineROI'
                if roi['kind'] == 'LineROI':
                    x1, y1 = roi['begin']
                    x2, _ = roi['end']
                    roi['end'] = x2, y1 + k*(x2 - x1)
                    self.roiSkewWidget.setRois(rois)
                    for it in csi.selectedItems:
                        itparams = it.transformParams
                        itparams['roiDispersionLine'] = [dict(r) for r in rois]

            self.acceptSkewBand()
        except Exception as err:
            print('Exception in calculateDispersion():')
            print(err)

    def acceptSkewBand(self):
        self.roiSkewWidget.syncRoi()
        rois = self.roiSkewWidget.getRois()  # roi geometries
        for roi in rois:
            if 'begin' in roi:
                roi['begin'] = tuple(float(x) for x in roi['begin'])
            if 'end' in roi:
                roi['end'] = tuple(float(x) for x in roi['end'])
        self.updateProp('roiDispersionLine', rois)

    # def showRoiSkewWidget(self, state):
    #     rois = self.roiSkewWidget.roiManager.getRois()  # roi objects
    #     if rois:
    #         visible = self.dispersionKind1.isChecked()
    #         for roi in rois:
    #             roi.setVisible(state and visible)

    def enableSubControls(self, subwidgets, state=True):
        for w in subwidgets:
            w.setEnabled(state)

    def extraSetUIFromData(self):
        if len(csi.selectedItems) == 0:
            return
        data = csi.selectedItems[0]
        if hasattr(data, 'xes2D'):
            self.roiWidget.dataToCount = data.xes2D  # to display roi counts
            self.roiWidget.dataToCountY = data.eraw
            self.roiSkewWidget.dataToCount = data.xes2D  # to display roi counts
            self.roiSkewWidget.dataToCountY = data.eraw
            dtparams = data.transformParams
            self.roiWidget.setRois(dict(dtparams['roiHERFD']))
            rois = dtparams['roiDispersionLine']
            for roi in rois:  # 'LineROI', optionally 'VerticalLineROI'
                if roi['kind'] == 'LineROI':
                    e = data.eraw
                    if not (e.min() <= roi['begin'][1] <= e.max()):
                        roi['begin'] = 0, e.mean()
                    if not (e.min() <= roi['end'][1] <= e.max()):
                        roi['end'] = data.xes2D.shape[1] // 2, e.min()
            self.roiSkewWidget.setRois(rois)

            if hasattr(data, 'theta2thetaBand'):  # comes from data file
                band = data.theta2thetaBand
                self.theta2thetaBeginEdit.setText(
                    ', '.join(f'{lim:.3f}' for lim in band['begin']))
                self.theta2thetaEndEdit.setText(
                    ', '.join(f'{lim:.3f}' for lim in band['end']))

            # kind = dtparams['dispersionCorrectionKind']
            # self.enableSubControls([self.threshold], kind == 0)
            # self.enableSubControls(
            #     [self.roiSkewWidget, self.theta2thetaPanel], kind == 1)

    # def extraPlot(self):
    #     if len(csi.selectedItems) == 0:
    #         return
    #     data = csi.selectedItems[0]
    #     dtparams = data.transformParams
    #     plot = self.node.widget.plot

    #     if dtparams['dispersionCorrection']:
    #         if dtparams['dispersionCorrectionKind'] == 0:  # detection
    #             legend = 'dispersion_line'
    #             curve = plot.getCurve(legend)
    #             x = data.skewx
    #             y = data.skewy
    #             if curve is None:
    #                 plot.addCurve(x, y, linestyle='-', color='magenta', z=5,
    #                               legend=legend, resetzoom=False)
    #             else:
    #                 curve.setData(x, y)
    #                 curve.setZValue(1)
    #             legend = 'dispersion_knots'
    #             curve = plot.getCurve(legend)
    #             x = data.skewx
    #             y = data.skewy0
    #             if curve is None:
    #                 plot.addCurve(x, y, linestyle=' ', symbol='o', color='red',
    #                               yerror=data.skewz, z=1, legend=legend,
    #                               resetzoom=False)
    #                 curve = plot.getCurve(legend)
    #                 curve.setSymbolSize(2)
    #             else:
    #                 curve.setData(x, y)
    #                 curve.setZValue(1)


class MuWidget(PropWidget):
    r"""
    The calculations are performed by :class:`.XAS_transforms.MakeChi`.

    .. tip::

       The range-selection widgets provide both an automatic option and a
       custom selection option. The latter can be defined interactively using
       the mouse in the plot or by entering values in the corresponding edit
       fields. Hovering the mouse over an edit field reveals the meaning of
       the *min* and *max* values -- these may represent fractions of a given
       range or absolute values in specific units. Likewise, the tooltip of
       the "auto" radio button indicates the automatically selected range.

    Edge position E₀
    ~~~~~~~~~~~~~~~~

    The three E₀ options give similar, still varying, results.

    +------------------+------------------+------------------+
    |   0: (µd)' max   | 1: (spline)' max | 2: µd' peak mean |
    +------------------+------------------+------------------+
    |    E₀=7112.498   |    E₀=7112.655   |    E₀=7112.333   |
    +------------------+------------------+------------------+
    |      |mu00|      |      |mu01|      |      |mu02|      |
    +------------------+------------------+------------------+

    .. |mu00| imagezoom:: _images/e0method0.png
    .. |mu01| imagezoom:: _images/e0method1.png
    .. |mu02| imagezoom:: _images/e0method2.png
       :loc: upper-right-corner

    When the absorption edge exhibits multiple maxima in its derivative, the
    edge position should be assigned to the first maximum. In such cases, the
    :math:`E_0` search interval should be defined so as to exclude the main
    derivative peak:

    .. imagezoom:: _images/e0range.png
       :align: center

    Energy calibration
    ~~~~~~~~~~~~~~~~~~

    The identified :math:`E_0` position can be aligned with a tabulated value,
    either selected from the drop-down list or entered manually.
    Alternatively, a fixed shift of :math:`E_0` can be specified.

    The first approach is recommended for reference materials with a known
    edge position (typically a metal foil), as it determines the appropriate
    :math:`E_0` offset. This offset can then be propagated to other spectra
    acquired during the same beamtime.

    In most cases, the energy correction is applied as a constant offset in
    the Bragg angle.

    Pre-edge background
    ~~~~~~~~~~~~~~~~~~~

    .. note::

       When "show subtracted" is unchecked, not only does the pre-edge
       background become visible, but edge normalization is also disabled.

    For transmission spectra, a Victoreen polynomial,
    :math:`aE^{-3} + bE^{-4}`, or a modified form,
    :math:`aE^{-3} + b`, is typically used. For fluorescence spectra, the
    background is usually modeled as either constant or linear.

    Pinhole correction
    ~~~~~~~~~~~~~~~~~~

    .. tip::

       The pinhole correction widget can be found in the "data correction"
       splitter, which is hidden by default. It can be revealed using the
       small vertical button located to the left of the transformation widget.

    The effect of pinholes in transmission spectra is modeled using a binary
    approximation: a fraction :math:`x` of the incident x-rays passes through
    pinholes without absorption, while the remaining fraction is absorbed by
    the sample. The transmitted intensity is then given by:

    :math:`I_1 = x I_0 + (1-x) I_0\exp(-(µd)_{true}) =
    I_0 \exp(-(µd)_{distorted})`.

    From this expression, the true absorption term can be recovered from the
    distorted one:

    :math:`(µd)_{true} =
    \ln \left(\frac{1-x}{\exp(-(µd)_{distorted}) - x}\right)`.

    When the sample is thick and its absorption is dominated by a filler
    material, a "pinhole" is probably not a true void that transmits the beam
    without any attenuation, but rather a region containing only the filler.
    For example, in a transmission liquid cell, a pinhole may result in a
    partial loss of the absorption edge while retaining substantial absorption
    from the liquid. The transmitted intensity can be expressed as

    :math:`I_1 = x I_0 + y I_0\exp(-z(µd)_{pre-edge}) +
    (1-x-y) I_0\exp(-(µd)_{true}) = I_0 \exp(-(µd)_{distorted})`,

    where a fraction :math:`x` of the incident x-rays passes through pinholes
    without attenuation, a fraction :math:`y` passes through the filler
    material (matrix) alone, and the corresponding absorption is modeled as a
    fraction :math:`z` of the extrapolated pre-edge absorption.

    The true absorption term can be recovered as:

    :math:`(µd)_{true} = \ln \left(\frac{1-x-y}{\exp(-(µd)_{distorted}) - x
    - y \exp(-z(µd)_{pre-edge})}\right)`.

    Instead of attempting to correct the pinhole effect, the pinhole-induced
    distortion can be incorporated directly into the Linear Combination Fit
    (LCF). The unknown parameters :math:`x`, :math:`y`, and :math:`z` can then
    be treated as fitting variables and determined simultaneously through the
    fitting procedure.

    Self-absorption correction
    ~~~~~~~~~~~~~~~~~~~~~~~~~~

    See the description of self-absorption correction, including its
    background and history, :ref:`here <sacorrection>`.

    .. tip::

       The self-absorption correction widget can be found in the "data
       correction" splitter, which is hidden by default. Use the small
       vertical button located to the left of the transformation widget to
       make it visible.

    Provide a chemical formula (see the given examples). Select a table of
    scattering factors from the drop-down list; the Chantler dataset is
    recommended. The parameter "calibration energy" specifies the energy at
    which the calibration constant :ref:`C is calculated <sacorrection>`.
    The status indicator below this field turns green if an absorption edge
    within the spectrum range is detected.

    The "fluorescence energy" parameter is currently a free input field but
    is planned to become a drop-down list in future versions. The three
    angular parameters are defined in the
    :ref:`geometry figure <sacorrection>`.

    .. note::

       The "thin" variant of the correction is computationally more demanding.


    Post-edge background and edge normalization
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

    The post-edge background is required for defining edge normalization. It
    is constructed using polynomial interpolation. The considerations for
    selecting the polynomial are the same as for the pre-edge background.

    .. note::

       The "show edge height normalized" checkbox is not specific to an
       individual data item but is a global display setting affecting all
       data items.

    .. note::

       The "show edge height normalized" option is disabled when the pre-edge
       background is displayed without subtraction.

    The post-edge background can also be displayed in a "flat"
    (horizontal) form. This representation can be useful for linear
    combination fitting and function fitting of :math:`\mu(E)`.

    Atomic-like absorption coefficient µ₀
    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

    A "µ₀ prior" curve is a step-like function derived from the absorption
    spectrum itself, optionally including a "white line". The sharp step can
    be smoothed, and the curve may also be vertically adjusted by applying a
    multiplicative factor.

    Two methods are available for constructing the spline: "through internal
    k-spaced knots" and "smoothing spline". The former method is generally
    preferable, as it restricts the spline to low-frequency variations,
    allowing :math:`\chi(k)` to retain its true structural oscillations. In
    contrast, the smoothing spline may partially suppress the signal in
    :math:`\chi(k)` by transferring it into :math:`\mu_0`, although this method
    is simpler to use and typically robust.

    .. tip::

       When optimizing :math:`\mu_0`, make the FT node visible by dragging it
       to another screen or docking it next to the µd(E) node, as shown in the
       figure below. The goal of optimization is to minimize the low-r portion
       of the FT curve, typically within the range 0 to 1 Å.

    +-----------+
    | |XAS-mu0| |
    +-----------+

    .. |XAS-mu0| imagezoom:: _images/XAS-mu0.gif
       :scalezoom: 70%
       :align: center
       :alt: &ensp;A demonstration of simultaneous observation of µd(E) and
             χ(r) during the optimization of µ₀.

    In the first µ₀ method ("through internal k-spaced knots"), a given number
    of knots are placed equidistantly in k-space, and a spline is constructed
    through them. The difference µ₀ − µ₀ prior can optionally be weighted by
    a :math:`k^{\rm exp\ weight}` factor. In addition, a selected number of
    the initial knots can vary in height to automatically minimize the low-r
    portion of the FT EXAFS. These variable knots are indicated by larger
    markers in the plot.

    The number of variable knots should be kept small (much smaller than the
    total number of knots) to ensure stable minimization.

    .. note::

       The minimization may occasionally become unstable, in which case the
       original (fixed) knot configuration can yield better results. This
       behavior is typically caused by strong correlations between the knots,
       leading to an ill-posed optimization problem.

    The second µ₀ method ("smoothing spline") depends on a smoothing parameter
    that is adjusted based on the low-r portion of the Fourier transform.
    When comparing the two methods, the first FT peak is generally lower with
    the smoothing spline. This reduction reflects partial signal loss, which
    may be acceptable if it remains smaller than the uncertainty in the
    first-shell coordination number.
    """

    name = u'subtract bknd and make µ\u2080'

    properties = {
        'subtract_preedge': True, 'normalize': True, 'flatten': False,
        'show_derivative': False, 'show_E0': True,
        'show_mu0': True, 'show_mu0_prior': False, 'show_post': False,
        'ystep': 0.2}

    extraLines = ('pre_edge', 'post_edge', 'mu0', 'mu0eknots',
                  'mu0eknots.varied', 'mu0prior', 'e0', 'mu_der',
                  'muconvdec', 'mudecdelta-', 'mudecdelta+')
    plotParams = {
        'pre_edge': {'linewidth': 1.0, 'linestyle': '-.'},
        'post_edge':  {'linewidth': 1.0, 'linestyle': '--'},
        'mu0': {'linewidth': 0.75, 'linestyle': '--'},
        'mu0eknots': {'linestyle': ' ', 'symbol': 'o', 'symbolsize': 3},
        'mu0prior': {'linewidth': 0.75, 'linestyle': ':'},
        'e0': {'linewidth': 0.5, 'linestyle': '-'},
        'mu_der': {'linewidth': 1.0, 'linestyle': '-', 'yaxis': 'right'},
        'muconvdec': {'linewidth': 3.0, 'linestyle': '-', 'dim': '88'},
    }
    cursorLabels = ['E', 'k', u'µd']

    extraDocs = 'self-absorption.rst', 'nogui.rst'  # files in ./doc

    def __init__(self, parent=None, node=None):
        super().__init__(parent, node)
        plot = self.node.widget.plot

        layout = qt.QVBoxLayout()

        layoutDM = qt.QHBoxLayout()
        self.checkBoxDerivative = qt.QCheckBox("plot µd'")
        self.checkBoxDerivative.setChecked(self.properties['show_derivative'])
        self.checkBoxDerivative.toggled.connect(
            partial(self.showSlot, 'show_derivative'))
        layoutDM.addWidget(self.checkBoxDerivative)
        self.checkBoxDerivativeRef = qt.QCheckBox("use (Eref)' instead")
        self.registerPropWidget(self.checkBoxDerivativeRef, 'use Eref',
                                'useERefCurve')
        layoutDM.addWidget(self.checkBoxDerivativeRef)
        layoutDM.addStretch()
        layout.addLayout(layoutDM)

        e0Panel = qt.QGroupBox(self)
        e0Panel.setFlat(False)
        e0Panel.setStyleSheet('QGroupBox[flat="false"] {font-weight: bold;}')
        e0Panel.setTitle('E\u2080')
        layoutE = qt.QVBoxLayout()
        layoutE.setContentsMargins(10, 2, 2, 2)

        smoothPanel = qt.QGroupBox(self)
        smoothPanel.setFlat(True)
        smoothPanel.setTitle('n-point smoothing of derivative')
        smoothPanel.setCheckable(True)
        self.registerPropWidget(smoothPanel, smoothPanel.title(), 'e0Smooth')
        layoutSm = qt.QHBoxLayout()
        layoutSm.setContentsMargins(10, 2,  2, 2)
        labeNSm = qt.QLabel('n =')
        layoutSm.addWidget(labeNSm)
        self.e0SmoothN = qt.QSpinBox()
        self.e0SmoothN.setToolTip(u'n ≥ 1')
        self.e0SmoothN.setMinimum(1)
        self.e0SmoothN.setFixedWidth(44)
        layoutSm.addWidget(self.e0SmoothN)
        layoutSm.addStretch()
        smoothPanel.setLayout(layoutSm)
        layoutE.addWidget(smoothPanel)
        self.registerPropWidget((labeNSm, self.e0SmoothN), 'n', 'e0SmoothN')

        e0WherePanel = qt.QGroupBox(self)
        e0WherePanel.setFlat(False)
        e0WherePanel.setTitle('position of E\u2080')
        layoutW = gco.QVBoxLayoutAbove()
        layoutW.setContentsMargins(10, 2, 2, 2)
        layoutW.setSpacing(2)

        checkBoxShowE0 = qt.QCheckBox('plot E\u2080', e0WherePanel)
        checkBoxShowE0.setChecked(self.properties['show_E0'])
        checkBoxShowE0.toggled.connect(partial(self.showSlot, 'show_E0'))
        layoutW.addExtraWidget(checkBoxShowE0)

        self.e0RangeWidget = RangeWidgetE0(
            self, plot, 'search range',
            'fractionMin, fractionMax of range [eMin, eMax]', 'E0-range',
            "#da70d6", "{0[0]:.3f}, {0[1]:.3f}",
            xtr.MakeChi.defaultParams['e0Where'])
        self.registerPropWidget(self.e0RangeWidget, 'E0 search range',
                                'e0Where')
        layoutW.addWidget(self.e0RangeWidget)

        e0Where0 = qt.QRadioButton(
            'simple maximum of derivative', e0WherePanel)
        layoutW.addWidget(e0Where0)
        e0Where1 = qt.QRadioButton(
            'maximum of cubic spline derivative', e0WherePanel)
        layoutW.addWidget(e0Where1)
        e0Where2 = qt.QRadioButton(
            'center of mass of spline derivative', e0WherePanel)
        layoutW.addWidget(e0Where2)
        e0WherePanel.setLayout(layoutW)
        layoutE.addWidget(e0WherePanel)
        self.registerExclusivePropGroup(
            e0WherePanel, (e0Where0, e0Where1, e0Where2), e0WherePanel.title(),
            'e0Method')

        layoutWE = qt.QHBoxLayout()
        layoutWE.setContentsMargins(0, 0, 0, 0)
        labelE0 = qt.QLabel('E\u2080 =')
        layoutWE.addWidget(labelE0)
        valueE0 = qt.QLabel('')
        self.registerStatusLabel(valueE0, 'e0', textFormat='.3f')
        layoutWE.addWidget(valueE0)
        layoutWE.addStretch()
        layoutE.addLayout(layoutWE)

        calibPanel = qt.QGroupBox(self)
        calibPanel.setTitle('need energy calibration')
        calibPanel.setCheckable(True)
        self.registerPropWidget(calibPanel, calibPanel.title(),
                                'needECalibration', transformNames='make chi')
        layoutCP = qt.QVBoxLayout()
        layoutCP.setContentsMargins(10, 2, 2, 2)
        layoutCP.setSpacing(2)

        layoutEref0 = qt.QHBoxLayout()
        layoutEref0.setContentsMargins(0, 0, 0, 0)
        howEref0 = qt.QRadioButton('assign to E\u2080 reference E', calibPanel)
        layoutEref0.addWidget(howEref0)
        self.comboEref = qt.QComboBox()
        self.comboEref.setEditable(True)
        energies = XAFSmass.read_energies()
        self.comboEref.addItems(energies)
        self.comboEref.lineEdit().setText('')
        layoutEref0.addWidget(self.comboEref)
        layoutCP.addLayout(layoutEref0)
        self.registerPropWidget(self.comboEref, 'reference energy', 'eRef',
                                convertType=self.energy_selected)

        layoutEref1 = qt.QHBoxLayout()
        layoutEref1.setContentsMargins(0, 0, 0, 0)
        howEref1 = qt.QRadioButton('shift E\u2080 by', calibPanel)
        layoutEref1.addWidget(howEref1)
        eShiftBox = qt.QDoubleSpinBox()
        eShiftBox.setMinimum(-1e5)
        eShiftBox.setMaximum(1e5)
        eShiftBox.setSingleStep(0.001)
        eShiftBox.setDecimals(3)
        eShiftBox.setAccelerated(True)
        self.registerPropWidget(eShiftBox, 'E0 shift', 'eShift')
        self.registerStatusLabel(eShiftBox, 'eShift')
        layoutEref1.addWidget(eShiftBox)
        layoutEref1.addStretch()
        layoutCP.addLayout(layoutEref1)

        layoutEref2 = qt.QHBoxLayout()
        layoutEref2.setContentsMargins(0, 0, 0, 0)
        labelApply = qt.QLabel('apply calibration as ')
        layoutEref2.addWidget(labelApply)
        eShiftKinds = qt.QComboBox()
        eShiftKinds.addItems(xtr.MakeChi.eShiftKinds)
        self.registerPropWidget(eShiftKinds, 'eShift kind', 'eShiftKind')
        layoutEref2.addWidget(eShiftKinds)
        layoutEref2.addStretch()
        layoutCP.addLayout(layoutEref2)

        calibPanel.setLayout(layoutCP)
        layoutE.addWidget(calibPanel)
        self.registerExclusivePropGroup(
            calibPanel, (howEref0, howEref1), calibPanel.title(),
            'eCalibrationMethod')

        e0Panel.setLayout(layoutE)
        layout.addWidget(e0Panel)

        decPanel = DeconvolutionGroupBox(self)
        tt = ('Deconvolution operation can be expensive.\n'
              'It is therefore enabled only when rebinning is active '
              '(in make χ widget).\n'
              'Do not apply it to many spectra simultaneously!')
        decPanel.setToolTip(tt)
        decPanel.setFlat(False)
        decPanel.setStyleSheet('QGroupBox[flat="false"] {font-weight: bold;}')
        self.registerPropWidget(decPanel, decPanel.title(),
                                'deconvNeeded', transformNames='make chi')
        self.registerPropWidget(
            (decPanel.labelKernel, decPanel.editKernel),
            'deconvolution kernel', 'deconvKernel', transformNames='make chi')
        self.registerPropWidget(
            (decPanel.labelReg, decPanel.editReg), 'deconvolution regularizer',
            'deconvReg', convertType=float, textFormat='.4g',
            transformNames='make chi')
        self.registerStatusLabel(decPanel.R, 'deconvRes.R',
                                 textFormat='<i>R</i>=@.2g', ignoreErrors=True)
        self.registerStatusLabel(decPanel.xi1, 'deconvRes.xi1',
                                 textFormat='ξ₁=@.2g', ignoreErrors=True)
        self.registerStatusLabel(decPanel.xi2, 'deconvRes.xi2',
                                 textFormat='ξ₂=@.2f', ignoreErrors=True)
        self.registerStatusLabel(decPanel.xi3, 'deconvRes.xi3',
                                 textFormat='ξ₃=@.2g', ignoreErrors=True)
        self.decPanel = decPanel
        layout.addWidget(decPanel)

        preedgePanel = qt.QGroupBox(self)
        preedgePanel.setFlat(False)
        preedgePanel.setStyleSheet(
            'QGroupBox[flat="false"] {font-weight: bold;}')
        preedgePanel.setTitle('pre-edge background')
        layoutP = gco.QVBoxLayoutAbove()
        layoutP.setContentsMargins(10, 2, 2, 2)
        layoutP.setSpacing(2)

        checkBoxShowPreEdge = qt.QCheckBox('show subtracted', preedgePanel)
        checkBoxShowPreEdge.setToolTip(
            'when not subtracted,\nedge normalization is off')
        checkBoxShowPreEdge.setChecked(self.properties['subtract_preedge'])
        checkBoxShowPreEdge.toggled.connect(self.subtractPreedgeSlot)
        layoutP.addExtraWidget(checkBoxShowPreEdge)

        self.preedgeRangeWidget = RangeWidgetPre(
            self, plot, 'energy range',
            'fractionMin, fractionMax of range [eMin, E0]', 'pre-edge',
            "#008b8b", "{0[0]:.2f}, {0[1]:.2f}",
            xtr.MakeChi.defaultParams['preedgeWhere'])
        self.registerPropWidget(self.preedgeRangeWidget, 'pre-edge range',
                                'preedgeWhere')
        layoutP.addWidget(self.preedgeRangeWidget)

        layoutPH = qt.QHBoxLayout()
        layoutPH.setContentsMargins(0, 0, 0, 0)
        layoutPH.setSpacing(2)
        self.preedgeStateButtons = gco.StateButtons(
            self, 'exponents', (-4, -3, 0, 1))
        self.registerPropWidget(self.preedgeStateButtons, 'pre-edge exponents',
                                'preedgeExps')
        layoutPH.addWidget(self.preedgeStateButtons)

        ttPinPre = 'To add an extra pin to the polynomial fit:'\
            '\n1) remove pre-edge subtraction and normalization,'\
            '\n2) click this button and then the node plot.'\
            '\nTo remove the pin, right-click in the plot.'\
            '\nIf this button is gray, there is a pin in the plot; '\
            'show it by removing pre-edge subtraction.'
        self.preedgePin = PointRoiWidget(
            self, plot, ttPinPre, 'pin-pre', "#008b8b")
        layoutPH.addWidget(self.preedgePin)
        layoutPH.addStretch()
        layoutP.addLayout(layoutPH)
        self.registerPropWidget(self.preedgePin, 'pre-edge pin point',
                                'preedgePinPoint')

        preedgePanel.setLayout(layoutP)
        layout.addWidget(preedgePanel)

        postedgePanel = qt.QGroupBox(self)
        postedgePanel.setFlat(False)
        postedgePanel.setTitle('post-edge bckgnd for normalization')
        postedgePanel.setStyleSheet(
            'QGroupBox[flat="false"] {font-weight: bold;}')
        layoutPo = gco.QVBoxLayoutAbove()
        layoutPo.setContentsMargins(10, 2, 2, 2)
        layoutPo.setSpacing(2)

        checkBoxShowPost = qt.QCheckBox('plot it', postedgePanel)
        checkBoxShowPost.setChecked(self.properties['show_post'])
        checkBoxShowPost.toggled.connect(partial(self.showSlot, 'show_post'))
        layoutPo.addExtraWidget(checkBoxShowPost)
        self.postedgeRangeWidget = RangeWidgetPost(
            self, plot, 'energy range', '[min, max] +E0 (eV)',
            'post-edge', "#8b8b00", "{0[0]:.1f}, {0[1]:.1f}",
            xtr.MakeChi.defaultParams['postedgeWhere'])
        self.registerPropWidget(self.postedgeRangeWidget, 'post-edge range',
                                'postedgeWhere')
        layoutPo.addWidget(self.postedgeRangeWidget)

        layoutPoH = qt.QHBoxLayout()
        layoutPoH.setContentsMargins(0, 0, 0, 0)
        layoutPoH.setSpacing(2)
        self.postedgeStateButtons = gco.StateButtons(
            self, 'exponents', (-3, -2, -1, 0, 1, 2), default=0)
        self.registerPropWidget(
            self.postedgeStateButtons, 'post-edge exponents', 'postedgeExps')
        layoutPoH.addWidget(self.postedgeStateButtons)
        ttPinPost = 'To add an extra pin to the polynomial fit:'\
            '\n1) activate pre-edge subtraction and remove normalization,'\
            '\n2) click this button and then the node plot.'\
            '\nTo remove the pin, right-click in the plot.'\
            '\nIf this button is gray, there is a pin in the plot; '\
            'show it by removing normalization.'
        self.postedgePin = PointRoiWidget(
            self, plot, ttPinPost, 'pin-post', "#8b8b00")
        layoutPoH.addWidget(self.postedgePin)
        layoutPoH.addStretch()
        layoutPo.addLayout(layoutPoH)
        self.registerPropWidget(self.postedgePin, 'post-edge pin point',
                                'postedgePinPoint')

        layoutSt = qt.QHBoxLayout()
        layoutSt.setContentsMargins(2, 2, 2, 2)
        labelSt = qt.QLabel('edge height =')
        layoutSt.addWidget(labelSt)
        valueSt = qt.QLabel('')
        self.registerStatusLabel(valueSt, 'edgeJump', textFormat='.4f')
        layoutSt.addWidget(valueSt)
        layoutSt.addStretch()
        layoutPo.addLayout(layoutSt)

        layoutN = qt.QHBoxLayout()
        layoutN.setContentsMargins(0, 0, 0, 0)
        if not self.properties['subtract_preedge']:
            self.properties['normalize'] = False
        self.checkBoxNormalize = qt.QCheckBox('show edge height normalized')
        self.checkBoxNormalize.setChecked(self.properties['normalize'])
        self.checkBoxNormalize.toggled.connect(self.normalizeSlot)
        layoutN.addWidget(self.checkBoxNormalize)
        if not self.properties['normalize']:
            self.properties['flatten'] = False
        self.checkBoxFlatten = qt.QCheckBox('show flat')
        self.checkBoxFlatten.setEnabled(self.properties['normalize'])
        self.checkBoxFlatten.setChecked(self.properties['flatten'])
        self.checkBoxFlatten.toggled.connect(partial(self.showSlot, 'flatten'))
        layoutN.addWidget(self.checkBoxFlatten)
        layoutPo.addLayout(layoutN)

        postedgePanel.setLayout(layoutPo)
        layout.addWidget(postedgePanel)

        mu0Panel = qt.QGroupBox(self)
        mu0Panel.setFlat(False)
        mu0Panel.setStyleSheet('QGroupBox[flat="false"] {font-weight: bold;}')
        mu0Panel.setTitle('atomic background µ\u2080')
        layoutM = gco.QVBoxLayoutAbove()
        layoutM.setContentsMargins(10, 2, 2, 2)

        checkBoxShowMu0 = qt.QCheckBox('plot µ\u2080', mu0Panel)
        checkBoxShowMu0.setChecked(self.properties['show_mu0'])
        checkBoxShowMu0.toggled.connect(partial(self.showSlot, 'show_mu0'))
        layoutM.addExtraWidget(checkBoxShowMu0)

        mu0PriorPanel = qt.QGroupBox(self)
        mu0PriorPanel.setFlat(False)
        mu0PriorPanel.setTitle('µ\u2080 prior')
        layoutMP = gco.QVBoxLayoutAbove()
        layoutMP.setContentsMargins(10, 2, 2, 2)
        layoutMP.setSpacing(2)

        checkBoxShowMu0P = qt.QCheckBox('plot µ\u2080 prior', mu0PriorPanel)
        checkBoxShowMu0P.setChecked(self.properties['show_mu0_prior'])
        checkBoxShowMu0P.toggled.connect(
            partial(self.showSlot, 'show_mu0_prior'))
        layoutMP.addExtraWidget(checkBoxShowMu0P)

        layoutMPV = qt.QHBoxLayout()
        layoutMPV.setContentsMargins(0, 0, 0, 0)
        whiteLine = qt.QCheckBox('white line')
        self.registerPropWidget(
            whiteLine, whiteLine.text(), 'mu0PriorIncludeWhiteLine')
        layoutMPV.addWidget(whiteLine)
        layoutMPV.addStretch()
        labelScale = qt.QLabel('×')
        layoutMPV.addWidget(labelScale)
        scaleV = qt.QDoubleSpinBox()
        scaleV.setMinimum(0.4)
        scaleV.setMaximum(2)
        scaleV.setSingleStep(0.01)
        scaleV.setDecimals(2)
        scaleV.setAccelerated(True)
        self.registerPropWidget(scaleV, 'mu0 prior scaling', 'mu0PriorVScale')
        layoutMPV.addWidget(scaleV)
        layoutMPV.addStretch()
        labelSmooth = qt.QLabel('smoothing')
        layoutMPV.addWidget(labelSmooth)
        smoothV = qt.QSpinBox()
        smoothV.setMinimum(0)
        self.registerPropWidget(
            smoothV, 'mu0 prior smoothing', 'mu0PriorSmoothN')
        layoutMPV.addWidget(smoothV)
        layoutMP.addLayout(layoutMPV)

        mu0PriorPanel.setLayout(layoutMP)
        layoutM.addWidget(mu0PriorPanel)

        layoutMPM = qt.QHBoxLayout()
        layoutMPM.setContentsMargins(0, 0, 0, 0)
        labelMethod = qt.QLabel('method')
        layoutMPM.addWidget(labelMethod)
        methods = qt.QComboBox()
        methods.addItems(xtr.MakeChi.mu0methods)
        self.registerPropWidget(methods, 'mu0 method', 'mu0method')
        layoutMPM.addWidget(methods)
        layoutMPM.addStretch()
        layoutM.addLayout(layoutMPM)

        mu0page0 = qt.QWidget()
        layoutMu0page0 = qt.QVBoxLayout()
        layoutMu0page0.setContentsMargins(0, 0, 0, 0)
        mu0page0.setLayout(layoutMu0page0)

        layoutMK = qt.QHBoxLayout()
        nKnots = qt.QLabel('knots')
        self.knotsBox = qt.QSpinBox()
        self.knotsBox.setMinimum(4)
        self.knotsBox.setMaximum(30)
        self.knotsBox.setToolTip('max 30')
        # self.knotsBox.valueChanged.connect(self.setKnotsSlot)
        self.registerPropWidget(self.knotsBox, 'knots, w', 'mu0knots')
        layoutMK.addWidget(nKnots)
        layoutMK.addWidget(self.knotsBox)

        labelMu0kw = qt.QLabel('exp weight')
        self.mu0kpowBox = qt.QSpinBox()
        self.mu0kpowBox.setMinimum(0)
        self.mu0kpowBox.setMaximum(5)
        self.registerPropWidget(self.mu0kpowBox, 'mu0kpow', 'mu0kpow')
        layoutMK.addStretch()
        layoutMK.addWidget(labelMu0kw)
        layoutMK.addWidget(self.mu0kpowBox)
        layoutMK.addStretch()
        layoutMu0page0.addLayout(layoutMK)

        self.ftMinimizeRangeWidget = AutoRangeWidget(
            self, 'FT, χ(r)',
            'optimize µ\u2080 knots by minimizing low-r FT',
            'minimize range [rMin, rMax] (Å)', 'min-FT-range',
            "#da7070", "{0[0]:.2f}, {0[1]:.2f}", [0., 1.])
        self.ftMinimizeRangeWidget.panel.setCheckable(True)
        self.ftMinimizeRangeWidget.editCustom.setSizePolicy(
            qt.QSizePolicy.Ignored, qt.QSizePolicy.Preferred)
        self.ftMinimizeRangeWidget.editCustom.setMinimumWidth(80)
        self.registerPropWidget(self.ftMinimizeRangeWidget.panel,
                                'minimize low-r FT', 'ftMinimize')
        self.registerPropWidget(self.ftMinimizeRangeWidget,
                                'optimize knots', 'ftMinRange')
        layoutMKFT = qt.QHBoxLayout()
        ftMinNKnotsLabel1 = qt.QLabel('knots to vary')
        layoutMKFT.addWidget(ftMinNKnotsLabel1)
        self.ftMinNKnotsBox = qt.QSpinBox()
        self.ftMinNKnotsBox.setMinimum(1)
        self.ftMinNKnotsBox.setMaximum(30)
        self.registerPropWidget(
            self.ftMinNKnotsBox, 'optimized knots', 'ftMinNKnots')
        layoutMKFT.addWidget(self.ftMinNKnotsBox)
        layoutMKFT.addStretch()
        self.ftMinimizeRangeWidget.panelLayout.insertLayout(0, layoutMKFT)
        ftMinNKnotsLabel2 = qt.QLabel('low-r range: ')
        self.ftMinimizeRangeWidget.rangeLayout.insertWidget(
            0, ftMinNKnotsLabel2)
        layoutMu0page0.addWidget(self.ftMinimizeRangeWidget)
        layoutMu0page0.addStretch()

        mu0page1 = qt.QWidget()
        layoutMu0page1 = qt.QVBoxLayout()
        layoutMu0page1.setContentsMargins(0, 0, 0, 0)
        mu0page1.setLayout(layoutMu0page1)

        layoutMSM = qt.QHBoxLayout()
        layoutMSM.setContentsMargins(0, 0, 0, 0)
        labelSm = qt.QLabel('smoothing factor')
        layoutMSM.addWidget(labelSm)
        sm = gco.EDoubleSpinBox(strFormat='{0:.1e}')
        sm.setValue(100)
        sm.setMinimum(1)
        sm.setMaximum(1e10)
        sm.setAccelerated(True)
        self.registerPropWidget(
            sm, 'mu0 smoothing factor', 'mu0smoothingFactor')
        layoutMSM.addWidget(sm)
        layoutMSM.addStretch()

        layoutMu0page1.addLayout(layoutMSM)
        layoutMu0page1.addStretch()

        self.stackedMu0MethodWidget = qt.QStackedWidget()
        self.stackedMu0MethodWidget.addWidget(mu0page0)
        self.stackedMu0MethodWidget.addWidget(mu0page1)
        methods.activated.connect(self.stackedMu0MethodWidget.setCurrentIndex)
        self.stackedMu0MethodWidget.setSizePolicy(
            qt.QSizePolicy.Expanding, qt.QSizePolicy.Fixed)

        layoutM.addWidget(self.stackedMu0MethodWidget)
        mu0Panel.setLayout(layoutM)
        layout.addWidget(mu0Panel)

        layout.addStretch()
        self.setLayout(layout)
        self.wasNeverPlotted = True

    # def setKnotsSlot(self, i):
    #     for data in csi.selectedItems:
    #         dtparams = data.transformParams
    #         if dtparams['ftMinNKnots'] > i-2:
    #             dtparams['ftMinNKnots'] = i-2
    #     self.ftMinNKnotsBox.setMaximum(i-2)

    def subtractPreedgeSlot(self, value):
        if len(csi.selectedItems) == 0:
            return
        self.checkBoxNormalize.setEnabled(value)
        self.properties['subtract_preedge'] = value
        if not value:
            self.properties['normalize'] = False
            self.checkBoxNormalize.setChecked(False)
            self.checkBoxNormalize.setToolTip(
                'disabled because preedge is not subtracted')

        plot = self.node.widget.plot
        # elim = plot.getXAxis().getLimits()
        # eMiddle = sum(elim) * 0.5
        ylim = plot.getYAxis().getLimits()
        data = csi.selectedItems[0]
        eMiddle = data.e0
        try:
            pe = interp1d(data.e, data.pre_edge, assume_sorted=True)
            peMiddle = pe(eMiddle)
            ylim = [yl-peMiddle if value else yl+peMiddle for yl in ylim]
            plot.getYAxis().setLimits(*ylim)
        except (ValueError, TypeError, AttributeError) as e:
            syslogger.log(
                100, 'Error in subtractPreedgeSlot() for spectrum {0}:\n{1}'
                .format(data.alias, e))
        csi.model.needReplot.emit(False, True, 'subtractPreedgeSlot')
        self.preedgePin.showRoi(bool(not value))
        self.preedgePin.enableAction(bool(not value))

    def energy_selected(self, txt=None):
        if txt is None:
            txt = self.comboEref.lineEdit().text()
        calibEnergy = txt
        try:
            calibEnergy = float(txt)
        except ValueError:
            st = str(txt).strip().split()
            if len(st) == 4:
                e = float(st[3])
                e = int(np.floor(e)) if e == np.floor(e) else e
                calibEnergy = e
                self.comboEref.lineEdit().setText(str(calibEnergy))
        return calibEnergy

    def normalizeSlot(self, value):
        if len(csi.selectedItems) == 0:
            return
        self.properties['normalize'] = value
        self.checkBoxFlatten.setEnabled(value)
        plot = self.node.widget.plot
        ylim = list(plot.getYAxis().getLimits())
        data = csi.selectedItems[0]
        try:
            ylim[1] *= 1./data.edge_step if value else data.edge_step
            plot.getYAxis().setLimits(*ylim)
        except ValueError as e:
            syslogger.log(
                100, 'Error in normalizeSlot() for spectrum {0}:\n{1}'
                .format(data.alias, e))
        csi.model.needReplot.emit(False, True, 'normalizeSlot')
        self.preedgePin.showRoi(bool(not value))
        self.postedgePin.showRoi(bool(not value))
        self.preedgePin.enableAction(bool(not value))
        self.postedgePin.enableAction(bool(not value))

    def showSlot(self, prop, value):
        self.properties[prop] = value
        csi.model.needReplot.emit(False, True, 'showSlot')
        if prop == 'show_post':
            self.postedgePin.showRoi(bool(value))
            self.postedgePin.enableAction(bool(value))

    def extraSetUIFromData(self):
        if len(csi.selectedItems) == 0:
            return
        data = csi.selectedItems[0]
        dtparams = data.transformParams
        self.stackedMu0MethodWidget.setCurrentIndex(dtparams['mu0method'])

        self.checkBoxDerivativeRef.setChecked(dtparams['useERefCurve'])
        if hasattr(data, 'eref'):
            self.checkBoxDerivativeRef.setEnabled(data.eref is not None)

    def extraPlot(self):
        plot = self.node.widget.plot
        ystep, iystep = None, 0
        try:
            ystep = self.properties['ystep']
        except Exception:
            ystep = None
        for data in csi.allLoadedItems:
            if not self.node.widget.shouldPlotItem(data):
                for extraLine in self.extraLines:
                    legend = '{0}.{1}'.format(data.alias, extraLine)
                    plot.remove(legend, kind='curve')
                continue
            dtparams = data.transformParams
            z = 1 if data in csi.selectedItems else 0
            if ystep is not None:
                dy = ystep*iystep
                iystep += 1
            else:
                dy = 0

            legend = '{0}.pre_edge'.format(data.alias)
            if (not self.properties['subtract_preedge']) and \
                    len(dtparams['preedgeExps']) > 0:
                curve = plot.getCurve(legend)
                if curve is None:
                    plot.addCurve(
                        data.e, data.pre_edge+dy,
                        **self.plotParams['pre_edge'],
                        color=data.color, z=z, legend=legend, resetzoom=False)
                else:
                    curve.setData(data.e, data.pre_edge+dy)
                    curve.setZValue(z)
            else:
                plot.remove(legend, kind='curve')

            legend = '{0}.post_edge'.format(data.alias)
            if self.properties['show_post']:
                pe = data.post_edge - data.pre_edge if \
                    self.properties['subtract_preedge'] else \
                    np.array(data.post_edge)
                if self.properties['normalize']:
                    if self.properties['flatten']:
                        pe /= data.post_edge - data.pre_edge
                    else:
                        pe /= data.edge_step
                curve = plot.getCurve(legend)
                if curve is None:
                    plot.addCurve(
                        data.e, pe+dy, **self.plotParams['post_edge'],
                        color=data.color, z=z, legend=legend, resetzoom=False)
                else:
                    curve.setData(data.e, pe+dy)
                    curve.setZValue(z)
            else:
                plot.remove(legend, kind='curve')

            legend = '{0}.mu0'.format(data.alias)
            if self.properties['show_mu0'] and hasattr(data, 'mu0'):
                pe = data.mu0 - data.pre_edge if \
                    self.properties['subtract_preedge'] else \
                    np.array(data.mu0)
                if self.properties['normalize']:
                    if self.properties['flatten']:
                        pe /= data.post_edge - data.pre_edge
                    else:
                        pe /= data.edge_step
                curve = plot.getCurve(legend)
                if curve is None:
                    plot.addCurve(
                        data.e, pe+dy, **self.plotParams['mu0'],
                        color=data.color, z=z, legend=legend, resetzoom=False)
                else:
                    curve.setData(data.e, pe+dy)
                    curve.setZValue(z)
            else:
                plot.remove(legend, kind='curve')

            legend = '{0}.mu0eknots'.format(data.alias)
            if self.properties['show_mu0'] and hasattr(data, 'mu0eknots') and \
                    (data.mu0eknots is not None):
                pre = interp1d(data.e, data.pre_edge, assume_sorted=True)
                post = interp1d(data.e, data.post_edge, assume_sorted=True)
                knotsx, knotsy = data.mu0eknots
                pe = knotsy - pre(knotsx) if \
                    self.properties['subtract_preedge'] else \
                    np.array(knotsy)
                if self.properties['normalize']:
                    if self.properties['flatten']:
                        pe /= post(knotsx) - pre(knotsx)
                    else:
                        pe /= data.edge_step

                curve = plot.getCurve(legend)
                plotProps = dict(self.plotParams['mu0eknots'])
                symbolsize = plotProps.pop('symbolsize', 3)
                if curve is None:
                    plot.addCurve(
                        knotsx, pe+dy, **plotProps,
                        color=data.color, z=z, legend=legend, resetzoom=False)
                else:
                    curve.setData(knotsx, pe+dy)
                    curve.setZValue(z)

                symbol = plotProps.get('symbol', None)
                if symbol is not None:
                    curve = plot.getCurve(legend)
                    if curve is not None:
                        if self.node.widget.backend['backend'] == 'opengl':
                            symbolsize *= 2
                        curve.setSymbolSize(symbolsize)
            else:
                plot.remove(legend, kind='curve')

            legend = '{0}.mu0eknots.varied'.format(data.alias)
            if self.properties['show_mu0'] and \
                hasattr(data, 'mu0eknotsVaried') and \
                    (data.mu0eknotsVaried is not None):
                knotsx, knotsy = data.mu0eknotsVaried
                pe = knotsy - pre(knotsx) if \
                    self.properties['subtract_preedge'] else \
                    np.array(knotsy)
                if self.properties['normalize']:
                    if self.properties['flatten']:
                        pe /= post(knotsx) - pre(knotsx)
                    else:
                        pe /= data.edge_step

                curve = plot.getCurve(legend)
                plotProps = dict(self.plotParams['mu0eknots'])
                symbolsize = plotProps.pop('symbolsize', 3) + 4
                if curve is None:
                    plot.addCurve(
                        knotsx, pe+dy, **plotProps,
                        color=data.color, z=z, legend=legend, resetzoom=False)
                else:
                    curve.setData(knotsx, pe+dy)
                    curve.setZValue(z)

                symbol = plotProps.get('symbol', None)
                if symbol is not None:
                    curve = plot.getCurve(legend)
                    if curve is not None:
                        if self.node.widget.backend['backend'] == 'opengl':
                            symbolsize *= 2
                        curve.setSymbolSize(symbolsize)
            else:
                plot.remove(legend, kind='curve')

            legend = '{0}.mu0prior'.format(data.alias)
            if self.properties['show_mu0_prior']:
                pe = data.mu0prior - data.pre_edge if \
                    self.properties['subtract_preedge'] else \
                    np.array(data.mu0prior)
                if self.properties['normalize']:
                    if self.properties['flatten']:
                        pe /= data.post_edge - data.pre_edge
                    else:
                        pe /= data.edge_step
                curve = plot.getCurve(legend)
                if curve is None:
                    plot.addCurve(
                        data.e, pe+dy, **self.plotParams['mu0prior'],
                        color=data.color, z=z, legend=legend, resetzoom=False)
                else:
                    curve.setData(data.e, pe+dy)
                    curve.setZValue(z)
            else:
                plot.remove(legend, kind='curve')

            legend = '{0}.e0'.format(data.alias)
            if self.properties['show_E0'] and hasattr(data, 'e0'):
                de = data.mu - data.pre_edge if \
                    self.properties['subtract_preedge'] else data.mu
                if self.properties['normalize']:
                    de = np.array(de) / data.edge_step  # make a copy
                # ylim = plot.getYAxis().getLimits()
                ylim = (0, de.max()) if self.properties['subtract_preedge'] \
                    else (de.min(), de.max())
                dyl = ylim[1] - ylim[0]
                ylim = ylim[0] + 0.05*dyl + dy, ylim[1] - 0.05*dyl + dy
                curve = plot.getCurve(legend)
                if curve is None:
                    plot.addCurve(
                        [data.e0, data.e0], ylim, **self.plotParams['e0'],
                        color=data.color, z=z, legend=legend, resetzoom=False)
                else:
                    curve.setData([data.e0, data.e0], ylim)
                    curve.setZValue(z)
            else:
                plot.remove(legend, kind='curve')

            legend = '{0}.mu_der'.format(data.alias)
            if self.properties['show_derivative']:
                if dtparams['useERefCurve'] and data.eref_der is not None:
                    mu_der = data.eref_der / data.edge_step \
                        if self.properties['normalize'] else data.eref_der
                else:
                    mu_der = data.mu_der / data.edge_step \
                        if self.properties['normalize'] else data.mu_der
                if mu_der is not None:
                    curve = plot.getCurve(legend)
                    if curve is None:
                        plot.addCurve(
                            data.e, mu_der, **self.plotParams['mu_der'],
                            color=data.color, z=z, legend=legend,
                            resetzoom=self.wasNeverPlotted)
                    else:
                        curve.setData(data.e, mu_der)
                        curve.setZValue(z)
                    self.wasNeverPlotted = False
                    plot.setGraphYLabel(label="$µd'$", axis='right')
            else:
                plot.remove(legend, kind='curve')

            legend = '{0}.muconvdec'.format(data.alias)
            if hasattr(data, 'muconvdec'):
                pe = data.muconvdec - data.pre_edge if \
                    self.properties['subtract_preedge'] else \
                    np.array(data.muconvdec)
                if self.properties['normalize']:
                    if self.properties['flatten']:
                        pe /= data.post_edge - data.pre_edge
                    else:
                        pe /= data.edge_step
                curve = plot.getCurve(legend)
                if curve is None:
                    plotParams = self.plotParams['muconvdec']
                    dim = plotParams.pop('dim', '88')
                    colorName = qt.QColor(data.color).name() + dim
                    plot.addCurve(
                        data.e, pe+dy, **plotParams,
                        color=colorName, z=-10, legend=legend, resetzoom=False)
                else:
                    curve.setData(data.e, pe+dy)
                    curve.setZValue(-5)
            else:
                plot.remove(legend, kind='curve')

            legendm = '{0}.mudecdelta-'.format(data.alias)
            legendp = '{0}.mudecdelta+'.format(data.alias)
            if hasattr(data, 'mudecdelta'):
                pe = data.mu - data.pre_edge if \
                    self.properties['subtract_preedge'] else \
                    np.array(data.mu)
                pem = (data.mu-data.mudecdelta) - data.pre_edge if \
                    self.properties['subtract_preedge'] else \
                    data.mu-data.mudecdelta
                pep = (data.mu+data.mudecdelta) - data.pre_edge if \
                    self.properties['subtract_preedge'] else \
                    data.mu+data.mudecdelta
                if self.properties['normalize']:
                    if self.properties['flatten']:
                        pe /= data.post_edge - data.pre_edge
                        pem /= data.post_edge - data.pre_edge
                        pep /= data.post_edge - data.pre_edge
                    else:
                        pe /= data.edge_step
                        pem /= data.edge_step
                        pep /= data.edge_step
                curve = plot.getCurve(legendm)
                if curve is None:
                    plotParams = {'linewidth': 0, 'linestyle': '-'}
                    colorName = qt.QColor(data.color).name() + '33'
                    plot.addCurve(
                        data.e, pem+dy, **plotParams,
                        fill=True, baseline=pe+dy,
                        color=colorName, z=-9, legend=legendm, resetzoom=False)
                else:
                    curve.setData(data.e, pem+dy)
                    curve._setBaseline(baseline=pe+dy)
                    curve.setZValue(-9)
                curve = plot.getCurve(legendp)
                if curve is None:
                    plotParams = {'linewidth': 0, 'linestyle': '-'}
                    colorName = qt.QColor(data.color).name() + '33'
                    plot.addCurve(
                        data.e, pep+dy, **plotParams,
                        fill=True, baseline=pe+dy,
                        color=colorName, z=-9, legend=legendp, resetzoom=False)
                else:
                    curve.setData(data.e, pep+dy)
                    curve._setBaseline(baseline=pe+dy)
                    curve.setZValue(-9)
            else:
                plot.remove(legendm, kind='curve')
                plot.remove(legendp, kind='curve')

    def extraPlotTransform(self, dataItem, xName, x, yName, y):
        if yName == 'mu':
            try:
                if self.properties['subtract_preedge']:
                    if self.properties['normalize']:
                        if self.properties['flatten']:
                            return x, dataItem.flat
                        else:
                            return x, dataItem.norm
                    else:
                        return x, y-dataItem.pre_edge
                else:
                    return x, y
            except Exception:
                return x, y
        else:
            return x, y

    @classmethod
    def cursorPositionCallback(cls, label, x, y):
        if len(csi.selectedItems) == 0:
            return '---'
        data = csi.selectedItems[0]

        if label == 'E':
            return x
        elif label == 'k':
            if not (hasattr(data, 'e') and hasattr(data, 'e0')):
                return '---'
            return ((x - data.e0)*xtr.eV2revA)**0.5 if x > data.e0 else '---'
        else:
            return y


class MuPinholeCorrection(PropWidget):
    r"""
    Help page under construction

    .. image:: _images/mickey-rtfm.gif
        :width: 309

    test link: `MAX IV Laboratory <https://www.maxiv.lu.se/>`_

    """

    name = 'pinhole correction'
    LOCATION = 'correction'

    updateSplitterButton = qt.Signal()

    def __init__(self, parent=None, node=None):
        super().__init__(parent, node)
        layout = qt.QVBoxLayout()
        layout.setContentsMargins(0, 0, 0, 0)

        phcPanel = qt.QGroupBox(self)
        phcPanel.customSignals = [self.updateSplitterButton, ]
        self.updateSplitterButton.connect(
            partial(self.highlightSplitterButton, phcPanel))
        phcPanel.setFlat(False)
        phcPanel.setTitle('pinhole correction')
        phcPanel.setCheckable(True)
        phcPanel.setStyleSheet('QGroupBox[flat="false"] {font-weight: bold;}')
        self.registerPropWidget(
            phcPanel, phcPanel.title(), 'pinholeCorrectionNeeded')

        layoutSA = qt.QVBoxLayout()
        layoutSA.setContentsMargins(2, 2, 2, 2)
        layoutC = qt.QHBoxLayout()
        layoutC.setContentsMargins(0, 0, 0, 0)
        hfractionLabel = qt.QLabel('empty pinhole fraction')
        layoutC.addWidget(hfractionLabel)
        hfractionBox = qt.QDoubleSpinBox()
        hfractionBox.setToolTip('0 ≤ fraction < 1')
        hfractionBox.setMinimum(0.0)
        # fractionBox.setMinimum(-0.99)
        hfractionBox.setMaximum(0.999)
        hfractionBox.setSingleStep(0.001)
        hfractionBox.setDecimals(3)
        self.registerPropWidget(hfractionBox, 'empty pinhole fraction',
                                'pinholeCorrectionDict.holeFraction')
        layoutC.addWidget(hfractionBox)
        layoutSA.addLayout(layoutC)

        layoutS = qt.QHBoxLayout()
        layoutS.setContentsMargins(0, 0, 0, 0)
        sfractionLabel = qt.QLabel('matrix pinhole fraction')
        layoutS.addWidget(sfractionLabel)
        sfractionBox = qt.QDoubleSpinBox()
        sfractionBox.setToolTip('0 ≤ fraction < 1')
        sfractionBox.setMinimum(0.0)
        # sfractionBox.setMinimum(-0.99)
        sfractionBox.setMaximum(0.999)
        sfractionBox.setSingleStep(0.01)
        sfractionBox.setDecimals(3)
        self.registerPropWidget(sfractionBox, 'matrix pinhole fraction',
                                'pinholeCorrectionDict.matrixFraction')
        layoutS.addWidget(sfractionBox)
        layoutSA.addLayout(layoutS)

        layoutM = qt.QHBoxLayout()
        layoutM.setContentsMargins(0, 0, 0, 0)
        mfractionLabel = qt.QLabel('matrix absorption fraction')
        layoutM.addWidget(mfractionLabel)
        mfractionBox = qt.QDoubleSpinBox()
        mfractionBox.setToolTip('0 ≤ absorption < 1 relative to background')
        mfractionBox.setMinimum(0.0)
        # mfractionBox.setMinimum(-0.99)
        mfractionBox.setMaximum(0.999)
        mfractionBox.setSingleStep(0.01)
        mfractionBox.setDecimals(3)
        self.registerPropWidget(mfractionBox, 'matrix absorption fraction',
                                'pinholeCorrectionDict.matrixAbsorption')
        layoutM.addWidget(mfractionBox)
        layoutSA.addLayout(layoutM)

        phcPanel.setLayout(layoutSA)
        layout.addWidget(phcPanel)

        self.setLayout(layout)

    def highlightSplitterButton(self, but):
        correctionWidgets = self.node.widget.correctionWidgets
        names = []
        for cw in correctionWidgets:
            if hasattr(cw, 'getCorrections'):
                names += [corr['name'] for corr in cw.getCorrections()]
        if but.isChecked():
            colors = dict(color1='#751515', color2='#ffc6c7', color3='#ffaaab')
            names += ['pinhole']
        else:
            return  # highlighted by other corrections
        splitterBut = self.node.widget.splitterButtons['data corrections']
        splitterBut.setHighlight(colors, names)


class MuSelfAbsorptionCorrection(PropWidget):
    r"""
    Help page under construction

    .. image:: _images/mickey-rtfm.gif
        :width: 309

    test link: `MAX IV Laboratory <https://www.maxiv.lu.se/>`_

    """

    name = 'self-absorption correction'
    LOCATION = 'correction'
    tables = ("Henke", "Brennan&Cowan", "Chantler (NIST)",
              "Chantler total (NIST)")
    tablesF = ("Henke", "BrCo", "Chantler", "Chantler total")

    RED_TXT = '<span style="font-weight:600;color:#aa0000;">{0}</span>'
    GREEN_TXT = '<span style="color:#00aa00;">{0}</span>'

    updateSplitterButton = qt.Signal()

    def __init__(self, parent=None, node=None):
        super().__init__(parent, node)
        layout = qt.QVBoxLayout()
        layout.setContentsMargins(0, 0, 0, 0)

        sacPanel = qt.QGroupBox(self)
        sacPanel.customSignals = [self.updateSplitterButton, ]
        self.updateSplitterButton.connect(
            partial(self.highlightSplitterButton, sacPanel))
        sacPanel.setFlat(False)
        sacPanel.setTitle('self-absorption correction')
        sacPanel.setCheckable(True)
        sacPanel.setStyleSheet(
            'QGroupBox[flat="false"] {font-weight: bold;}')
        self.registerPropWidget(
            sacPanel, sacPanel.title(), 'selfAbsorptionCorrectionNeeded')
        layoutSA = qt.QVBoxLayout()
        layoutSA.setContentsMargins(2, 2, 2, 2)

        layoutC = qt.QHBoxLayout()
        layoutC.setContentsMargins(0, 0, 0, 0)
        labelCompound1 = qt.QLabel('compound')
        layoutC.addWidget(labelCompound1)
        labelCompound2 = qt.QLabel(
            '<i>e.g.</i> Cu(NO3)2 <i>or</i> Pd%1.5C')
        labelCompound2.setTextInteractionFlags(
            qt.Qt.TextInteractionFlags(qt.Qt.TextSelectableByMouse))
        layoutC.addWidget(labelCompound2)
        layoutSA.addLayout(layoutC)

        compoundEdit = qt.QLineEdit()
        self.registerPropWidget(
            compoundEdit, 'self-absorption correction chemical formula',
            'selfAbsorptionCorrectionDict.corrChemFormula')
        layoutSA.addWidget(compoundEdit)

        layoutM = qt.QHBoxLayout()
        layoutM.setContentsMargins(0, 0, 0, 0)
        compoundMassLabel = qt.QLabel("M (g/mol) =")
        layoutM.addWidget(compoundMassLabel)
        compoundMass = qt.QLabel("")
        self.registerStatusLabel(
            compoundMass, 'selfAbsorptionCorrectionDict.corrChemFormulaM',
            textFormat='.3f', ignoreErrors=True)
        layoutM.addWidget(compoundMass)
        layoutM.addStretch()
        layoutSA.addLayout(layoutM)

        layoutT = qt.QHBoxLayout()
        layoutT.setContentsMargins(0, 0, 0, 0)
        tableLabel = qt.QLabel("f data table")
        layoutT.addWidget(tableLabel)
        tableCB = qt.QComboBox()
        tableCB.addItems(self.tables)
        self.registerPropWidget(
            tableCB, 'self-absorption correction data tabulation',
            'selfAbsorptionCorrectionDict.corrDataTable',
            compareWith=self.tablesF)
        layoutT.addWidget(tableCB)
        layoutSA.addLayout(layoutT)

        layoutCE = qt.QHBoxLayout()
        layoutCE.setContentsMargins(0, 0, 0, 0)
        calibELabel = qt.QLabel("calibration energy")
        calibELabel.setToolTip('somewhere above the edge')
        layoutCE.addWidget(calibELabel)
        calibEEdit = qt.QLineEdit()
        calibEEdit.setToolTip('somewhere above the edge')
        layoutCE.addWidget(calibEEdit)
        self.registerPropWidget(
            calibEEdit, 'self-absorption correction calibration energy',
            'selfAbsorptionCorrectionDict.corrCalibEnergy', textFormat='.1f',
            convertType=float)
        layoutSA.addLayout(layoutCE)

        self.jumpLabel = qt.QLabel("")
        self.registerStatusLabel(
            self.jumpLabel, 'selfAbsorptionCorrectionDict.corrJumpStr',
            ignoreErrors=True,
            styleDict={"Δσ": self.GREEN_TXT, "no": self.RED_TXT})
        layoutSA.addWidget(self.jumpLabel)

        layoutFE = qt.QHBoxLayout()
        layoutFE.setContentsMargins(0, 0, 0, 0)
        fluoELabel = qt.QLabel("fluorescence energy")
        layoutFE.addWidget(fluoELabel)
        fluoEEdit = qt.QLineEdit()
        layoutFE.addWidget(fluoEEdit)
        self.registerPropWidget(
            fluoEEdit, 'self-absorption correction fluorescence energy',
            'selfAbsorptionCorrectionDict.corrFluoEnergy', textFormat='.1f',
            convertType=float)
        layoutSA.addLayout(layoutFE)

        layoutA = qt.QHBoxLayout()
        layoutA.setContentsMargins(0, 0, 0, 0)
        phiLabel = qt.QLabel("φ(°)")
        layoutA.addWidget(phiLabel)
        phiEdit = qt.QLineEdit()
        phiEdit.setMinimumWidth(30)
        layoutA.addWidget(phiEdit)
        self.registerPropWidget(
            phiEdit, 'self-absorption correction phi angle',
            'selfAbsorptionCorrectionDict.corrPhiDeg', textFormat='.1f',
            convertType=float)
        thetaLabel = qt.QLabel("θ(°)")
        layoutA.addWidget(thetaLabel)
        thetaEdit = qt.QLineEdit()
        thetaEdit.setMinimumWidth(30)
        layoutA.addWidget(thetaEdit)
        self.registerPropWidget(
            thetaEdit, 'self-absorption correction theta angle',
            'selfAbsorptionCorrectionDict.corrThetaDeg', textFormat='.1f',
            convertType=float)
        tauLabel = qt.QLabel("τ(°)")
        layoutA.addWidget(tauLabel)
        tauEdit = qt.QLineEdit()
        tauEdit.setMinimumWidth(30)
        layoutA.addWidget(tauEdit)
        self.registerPropWidget(
            tauEdit, 'self-absorption correction tau angle',
            'selfAbsorptionCorrectionDict.corrTauDeg', textFormat='.1f',
            convertType=float)
        layoutSA.addLayout(layoutA)

        kindWidget = gco.StateButtonsExclusive(
            self, 'formula', ('thick', 'thin (general)'))
        self.registerPropWidget(
            kindWidget, 'self-absorption correction formula',
            'selfAbsorptionCorrectionDict.corrFormula')
        kindWidget.statesActive.connect(self.enableThickness)

        layoutSA.addWidget(kindWidget)

        layoutTh = qt.QHBoxLayout()
        layoutTh.setContentsMargins(0, 0, 0, 0)
        self.thicknessLabel = qt.QLabel("thickness (edge jump)")
        layoutTh.addWidget(self.thicknessLabel)
        self.thicknessEdit = qt.QLineEdit()
        layoutTh.addWidget(self.thicknessEdit)
        self.registerPropWidget(
            self.thicknessEdit, 'self-absorption correction thickness',
            'selfAbsorptionCorrectionDict.corrThickness', textFormat='.2f',
            convertType=float)
        layoutSA.addLayout(layoutTh)

        sacPanel.setLayout(layoutSA)
        layout.addWidget(sacPanel)

        self.setLayout(layout)

    def highlightSplitterButton(self, but):
        correctionWidgets = self.node.widget.correctionWidgets
        names = []
        for cw in correctionWidgets:
            if hasattr(cw, 'getCorrections'):
                names += [corr['name'] for corr in cw.getCorrections()]
        if but.isChecked():
            colors = dict(color1='#751515', color2='#ffc6c7', color3='#ffaaab')
            names += ['self-absorption']
        else:
            return  # highlighted by other corrections
        splitterBut = self.node.widget.splitterButtons['data corrections']
        splitterBut.setHighlight(colors, names)

    def extraSetUIFromData(self):
        if len(csi.selectedItems) == 0:
            return
        data = csi.selectedItems[0]
        dtparams = data.transformParams
        saDict = dtparams['selfAbsorptionCorrectionDict']
        ckind = saDict['corrFormula']
        for w in [self.thicknessLabel, self.thicknessEdit]:
            w.setEnabled(ckind != 'thick')
        # if ckind == 'thick':
        #     self.thicknessEdit.setText('')
        saNeeded = dtparams['selfAbsorptionCorrectionNeeded']
        self.jumpLabel.setEnabled(saNeeded)

    def enableThickness(self, active):
        for w in [self.thicknessLabel, self.thicknessEdit]:
            w.setEnabled(active != 'thick')


class ChiWidget(PropWidget):
    r"""
    Data rebinning
    ~~~~~~~~~~~~~~

    .. imagezoom:: _images/rebin.png
       :scalezoom: 120%
       :align: right
       :loc: upper-right-corner
       :alt: &ensp;The rebin widget.

    If the energy scan is performed continuously with a constant slew rate,
    the resulting spectrum is typically strongly oversampled. This means that
    several experimental points fall within a single :math:`dk` interval of
    :math:`\chi(k)`. Moreover, the :math:`dk` intervals correspond to
    increasingly larger energy ranges toward the end of the spectrum, so that
    more experimental points are grouped within each interval.

    These points can be averaged within each interval; this procedure is
    referred to as *rebinning*.

    The rebinning table defines four regions by specifying their boundaries
    and step sizes in either energy or k-space.

    .. tip::

       Hover the mouse pointer over any table cell to see a tooltip
       describing the meaning of its value.

    k range
    ~~~~~~~

    .. imagezoom:: _images/krange.png
       :scalezoom: 120%
       :align: right
       :loc: upper-right-corner
       :alt: &ensp;The k range panel.

    The desired k-range can be set either using the spin box controls or
    interactively via the range selection widget in the plot.

    .. note::

       The default maximum k-value is not set to the end of the spectrum.
       Check the "data k max" value and use the |icoLast| button to extend
       the range to its maximum.

    .. |icoLast| image:: /_images/last.png
       :width: 12

    Denoising
    ~~~~~~~~~

    Denoising utilizes ``scipy.signal.butter()``. The two parameters,
    *order* and *low-pass frequency*, correspond to the first two arguments
    of ``scipy.signal.butter()``. The calculated noise level is defined as
    the normalized difference between the original and the denoised
    :math:`\chi \cdot k^w` curve (see tooltip for details).

    FT window
    ~~~~~~~~~

    The tapered FT window functions (the last three options in the list)
    are defined by two parameters: the width of the tapered region and the
    minimum value reached at the ends. These parameters can be adjusted
    either via the spin box controls or interactively using the pointer
    widget in the plot. The pointer can be dragged within the top-left
    quadrant of the plot.

    .. note::

       The true maximum value of the FT window function is 1. However, its
       *displayed* height is scaled to match the vertical range of the
       data. This scaling may interfere with auto-zooming. In such cases,
       temporarily hide the window, perform auto-zooming, and then display
       the window again.

    """

    name = u'rebin and make χ'

    properties = {'show_zero_grid_line': True, 'k_range_visible': True,
                  'show_ft_window': True, 'show_bft': False, 'ystep': 0.}

    captions = 'pre-edge', 'edge', 'post-edge', 'EXAFS'
    deltas = (['dE', 1.0, 0.1, 10, 0.1],  # label, value, min, max, step
              ['dE', 0.2, 0.02, 2, 0.02],
              ['dE', 0.4, 0.04, 4, 0.02],
              ['dk', 0.025, 0.005, 0.2, 0.001])
    splitters = (['E0+', -20, -200, 0, 1],  # label, value, min, max, step
                 ['E0+', 50., 0, 200, 2],
                 ['kmin', 2.1, 0, 5, 0.1],
                 ['kmax', 'inf', 0, 'inf', 0.1])
    defaultRegions = captions, deltas, splitters
    plotParams = {
        'ftwindow': {'linewidth': 0.75, 'linestyle': '-',
                     'color': '#88888844'},
        'bft': {'linewidth': 1.25, 'linestyle': '--'},
    }

    cursorLabels = ['k', 'E', u'χ']

    def __init__(self, parent=None, node=None):
        super().__init__(parent, node)
        plot = self.node.widget.plot

        layout = qt.QVBoxLayout()

        rebinPanel = qt.QGroupBox(self)
        rebinPanel.setFlat(False)
        rebinPanel.setTitle('rebin energy axis')
        rebinPanel.setCheckable(True)
        rebinPanel.setStyleSheet(
            'QGroupBox[flat="false"] {font-weight: bold;}')
        self.registerPropWidget(rebinPanel, rebinPanel.title(), 'rebinNeeded')
        layoutRB = qt.QVBoxLayout()
        layoutRB.setContentsMargins(2, 2, 2, 2)
        self.regionsWidget = DataRebinWidget(self, self.defaultRegions)
        layoutRB.addWidget(self.regionsWidget)
        # self.acceptButton = qt.QPushButton('Accept regions')
        # layoutRB.addWidget(self.acceptButton, 1)
        self.regionsWidget.regionsChanged.connect(self.acceptRebinRegions)
        self.registerPropWidget(
            [self.regionsWidget.splittersView, self.regionsWidget.deltasView],
            'rebinRegions', 'rebinRegions')
        rebinPanel.setLayout(layoutRB)
        layout.addWidget(rebinPanel)

        krangePanel = qt.QGroupBox(self)
        krangePanel.setFlat(False)
        krangePanel.setTitle('k range')
        krangePanel.setStyleSheet(
            'QGroupBox[flat="false"] {font-weight: bold;}')

        layoutK = qt.QVBoxLayout()
        layoutK.setContentsMargins(2, 0, 2, 2)
        self.krange = SplitRangeWidget(
            self, plot, ('k min', 'k max'), [0, 10, 0.1, 3],
            [0, None, 0.1, 3], 'k-range', '#ff5500', [1.5, None],
            addVisibleCB=True)
        self.registerPropWidget(self.krange, 'k-range', 'krange')
        layoutK.addWidget(self.krange)
        self.krange.setRangeVisible(self.properties['k_range_visible'])

        layoutDK = self.krange.layout()
        labelDataKMax = qt.QLabel('data k max')
        layoutDK.addWidget(labelDataKMax, 1, 3)
        datakmaxValue = qt.QLabel('')
        self.registerStatusLabel(datakmaxValue, 'datakmax', textFormat='.3f')
        layoutDK.addWidget(datakmaxValue, 1, 4)
        datakmaxButton = qt.QToolButton()
        datakmaxButton.setFixedSize(16, 16)
        datakmaxButton.setIcon(icons.getQIcon('last'))
        datakmaxButton.setToolTip("Set k max from data")
        datakmaxButton.clicked.connect(self.setkmaxFromData)
        color = qt.QColor(gco.COLOR_LOAD_CAN)
        color.setAlphaF(0.32)
        datakmaxButton.setStyleSheet("QToolButton{border-radius: 8px;}"
                                     "QToolButton:hover{background-color: " +
                                     color.name(qt.QColor.HexArgb) + ";}")
        layoutDK.addWidget(datakmaxButton, 1, 5)
        layoutDK.setColumnStretch(6, 1)

        dk = qt.QLabel('dk')
        layoutDK.addWidget(dk, 3, 0, qt.Qt.AlignRight)
        self.dkBox = qt.QDoubleSpinBox()
        self.dkBox.setMinimum(0.005)
        self.dkBox.setMaximum(0.1)
        self.dkBox.setSingleStep(0.005)
        self.dkBox.setDecimals(3)
        self.registerPropWidget(self.dkBox, 'dk', 'dk', dataItems="all")
        layoutDK.addWidget(self.dkBox, 3, 1)

        krangePanel.setLayout(layoutK)
        layout.addWidget(krangePanel)

        layoutkw = qt.QHBoxLayout()
        labelkw = qt.QLabel('×k<sup>w</sup>, w=')
        layoutkw.addWidget(labelkw)
        self.kw = qt.QSpinBox()
        self.kw.setToolTip(u'×k^w, 0 ≤ w ≤ 3')
        self.kw.setMinimum(0)
        self.kw.setMaximum(3)
        self.registerPropWidget((self.kw, labelkw), 'w in k^w', 'kw')
        layoutkw.addWidget(self.kw)
        labelkw2 = qt.QLabel('(applied to all)')
        layoutkw.addWidget(labelkw2)
        layoutkw.addStretch()
        layout.addLayout(layoutkw)

        denoisePanel = qt.QGroupBox(self)
        denoisePanel.setFlat(False)
        denoisePanel.setTitle('denoise')
        denoisePanel.setCheckable(True)
        denoisePanel.setStyleSheet(
            'QGroupBox[flat="false"] {font-weight: bold;}')
        self.registerPropWidget(
            denoisePanel, denoisePanel.title(), 'denoiseNeeded')
        layoutDN = qt.QVBoxLayout()
        layoutDN.setContentsMargins(2, 2, 2, 2)
        layoutdo = qt.QHBoxLayout()
        labeldo = qt.QLabel('order')
        layoutdo.addWidget(labeldo)
        spinboxdo = qt.QSpinBox()
        spinboxdo.setToolTip(u'0 ≤ order ≤ 50')
        spinboxdo.setMinimum(0)
        spinboxdo.setMaximum(50)
        layoutdo.addWidget(spinboxdo)
        layoutdo.addStretch()
        self.registerPropWidget(
            (labeldo, spinboxdo), 'denoise order', 'denoiseOrder')
        labeldc = qt.QLabel('lowpass frequency')
        layoutdo.addWidget(labeldc)
        spinboxdc = qt.QDoubleSpinBox()
        spinboxdc.setMinimum(0)
        spinboxdc.setMaximum(20)
        spinboxdc.setSingleStep(0.5)
        spinboxdc.setDecimals(1)
        spinboxdc.setAccelerated(True)
        layoutdo.addWidget(spinboxdc)
        layoutDN.addLayout(layoutdo)
        self.registerPropWidget(
            (labeldc, spinboxdc), 'lowpass frequency', 'denoiseFrequency')
        layoutnl = qt.QHBoxLayout()
        labelnl = qt.QLabel('noise level')
        tt = \
            'defined as N/S = √Σₖ(χ·kᵂ-χ(denoised)·kᵂ)² / √Σₖ(χ(denoised)·kᵂ)²'
        labelnl.setToolTip(tt)
        layoutnl.addWidget(labelnl)
        self.valueNoiseLevel = qt.QLabel()
        self.valueNoiseLevel.setToolTip(tt)
        layoutnl.addWidget(self.valueNoiseLevel)
        layoutDN.addLayout(layoutnl)
        self.registerStatusLabel(
            self.valueNoiseLevel, 'noiseLevel', textFormat='.4f')
        denoisePanel.setLayout(layoutDN)
        layout.addWidget(denoisePanel)

        ftPanel = qt.QGroupBox(self)
        ftPanel.setFlat(False)
        ftPanel.setTitle('FT window')
        ftPanel.setStyleSheet('QGroupBox[flat="false"] {font-weight: bold;}')

        # layoutFT = qt.QVBoxLayout()
        layoutFT = gco.QVBoxLayoutAbove()
        layoutFT.setContentsMargins(2, 0, 2, 2)

        checkBoxShowWindow = qt.QCheckBox('plot it', ftPanel)
        checkBoxShowWindow.setChecked(self.properties['show_ft_window'])
        checkBoxShowWindow.toggled.connect(
            partial(self.showSlot, 'show_ft_window'))
        layoutFT.addExtraWidget(checkBoxShowWindow)

        self.ftWindowKind = qt.QComboBox()
        self.ftWindowKind.addItems(uft.ft_windows)
        self.registerPropWidget(
            self.ftWindowKind, 'FT window', 'ftWindowKind',
            dataItems="all", compareWith=uft.ft_windows)
        self.ftWindowKind.currentIndexChanged.connect(self.updateFTwindow)
        layoutFT.addWidget(self.ftWindowKind)

        self.ftWidthAndMin = RangeWidgetFTWidthAndMin(
            self, plot, ('width', 'minimum'), [0., 10.0, 0.1, 2],
            [0.0, 1.0, 0.01, 3], 'FT window\nwidth,FT window\nminimum',
            self.plotParams['ftwindow']['color'], [0.5, 0.1])
        self.registerPropWidget(
            self.ftWidthAndMin, 'FT window width and min', 'ftWindowProp',
            dataItems="all")
        layoutFT.addWidget(self.ftWidthAndMin)

        ftPanel.setLayout(layoutFT)
        layout.addWidget(ftPanel)

        checkBoxShowBFT = qt.QCheckBox('show BFT (aka χ\u0303(k)) here')
        checkBoxShowBFT.setChecked(self.properties['show_bft'])
        checkBoxShowBFT.toggled.connect(partial(self.showSlot, 'show_bft'))
        layout.addWidget(checkBoxShowBFT)

        layout.addStretch()
        self.setLayout(layout)

    def acceptRebinRegions(self):
        regions = self.regionsWidget.getRegions()
        self.updateProp('rebinRegions', regions)

    def updateStatusWidgets(self):
        if len(csi.selectedItems) == 0:
            return
        super().updateStatusWidgets()
        data = csi.selectedItems[0]
        dtparams = data.transformParams
        self.regionsWidget.setBinNumbers(0, dtparams['nbinOriginal'])
        self.regionsWidget.setBinNumbers(1, dtparams['nbinNew'])
        self.regionsWidget.setBinNumbers(2, dtparams['binDistrNew'])

        allRebinned = False
        for item in csi.selectedItems:
            dtparams = item.transformParams
            if not dtparams['rebinNeeded']:
                break
        else:
            allRebinned = True
        muWidget = csi.nodes[u'µd'].widget.transformWidgets[0]
        muWidget.decPanel.setEnabled(allRebinned)

    def extraSetUIFromData(self):
        if len(csi.selectedItems) == 0:
            return
        data = csi.selectedItems[0]
        dtparams = data.transformParams
        self.regionsWidget.setRegions(dict(dtparams['rebinRegions']))
        if self.ftWidthAndMin.roi is not None:
            ind = self.ftWindowKind.currentIndex()
            self.ftWidthAndMin.roi.setVisible(
                ind > 1 and self.properties['show_ft_window'])

    def extraPlotActionAfterTransform(self, props):
        if 'kw' in props:
            plot = self.node.widget.plot
            plot.removeCurve('FT window')
            plot.resetZoom()
            nextNodeInd = list(csi.nodes.keys()).index(self.node.name) + 1
            nextNodeName = list(csi.nodes.keys())[nextNodeInd]
            nextNode = csi.nodes[nextNodeName]
            w = nextNode.widget.transformWidgets[0]
            plot = nextNode.widget.plot
            plot.removeCurve('BFT window')
            plot.resetZoom()
            w.showNegativeSlot(w.properties['show_negative'])

    def setkmaxFromData(self):
        if len(csi.selectedItems) == 0:
            return
        data = csi.selectedItems[0]
        dtparams = data.transformParams
        kmin = dtparams['krange'][0]
        kmax = dtparams['datakmax']
        self.krange.setRange([kmin, kmax])
        self.krange.roi.setMax(kmax)
        self.updateProp('krange', [kmin, kmax])

    def extraPlot(self):
        if len(csi.selectedItems) == 0:
            return
        data = csi.selectedItems[0]
        dtparams = data.transformParams

        plot = self.node.widget.plot
        ystep, iystep = None, 0
        try:
            ystep = self.properties['ystep']
        except Exception:
            ystep = None
        self.ftWidthAndMin.fromSpinBox(100)
        if hasattr(data, 'ftwindow'):
            legend = 'hline'
            marker = plot._getMarker(legend)
            if marker is None:
                if self.properties['show_zero_grid_line']:
                    plot.addYMarker(y=0, color='gray', legend=legend)

            legend = 'FT window'
            if self.properties['show_ft_window']:
                ymax = plot.getYAxis().getLimits()[1] if plot.maxAllY is None \
                    else plot.maxAllY
                ymax *= RangeWidgetFTWidthAndMin.plotFactor
                curve = plot.getCurve(legend)
                if curve is None:
                    plot.addCurve(
                        data.k, data.ftwindow*ymax, yaxis='left',
                        **self.plotParams['ftwindow'], legend=legend,
                        resetzoom=False)
                else:
                    curve.setData(data.k, data.ftwindow*ymax)
            else:
                plot.remove(legend, kind='curve')

        for data in csi.allLoadedItems:
            if ystep is not None:
                dy = ystep*iystep
                iystep += 1
            else:
                dy = 0
            legend = '{0}.bft'.format(data.alias)
            showCurve = self.node.widget.shouldPlotItem(data) and \
                self.properties['show_bft']
            if showCurve:
                z = 1 if data in csi.selectedItems else 0
                curve = plot.getCurve(legend)
                if curve is None:
                    plot.addCurve(
                        data.bftk, data.bft+dy, **self.plotParams['bft'],
                        color=data.color, z=z, legend=legend, resetzoom=False)
                else:
                    curve.setData(data.bftk, data.bft+dy)
                    curve.setZValue(z)
            else:
                plot.remove(legend, kind='curve')
        kw = dtparams['kw']
        if kw == 1:
            skw = u'·k (Å'+u"\u207B"+u'¹)'
        elif kw == 2:
            skw = u'·k² (Å'+u"\u207B"+u'²)'
        elif kw == 3:
            skw = u'·k³ (Å'+u"\u207B"+u'³)'
        else:
            skw = u''
        plot.plotLeftYLabel = u'χ'+skw
        plot.setGraphYLabel(label=plot.plotLeftYLabel, axis='left')
        # plot.setGraphYLabel(label='FT window', axis='right')  # not good
        if dtparams['denoiseNeeded']:
            kw = dtparams['kw']
            v = dtparams['noiseLevel']
            if kw == 1:
                c = 'green' if v < 0.025 else 'red' if v > 0.25 else 'black'
            elif kw == 2:
                c = 'green' if v < 0.05 else 'red' if v > 0.5 else 'black'
            elif kw == 3:
                c = 'green' if v < 0.1 else 'red' if v > 1.0 else 'black'
            else:
                return
            self.valueNoiseLevel.setStyleSheet(
                "QLabel {color: "+c+"; font: bold 12px;}")

    def updateFTwindow(self, ind):
        self.ftWidthAndMin.setVisible(ind > 1)
        if self.ftWidthAndMin.roi is not None:
            self.ftWidthAndMin.roi.setVisible(
                ind > 1 and self.properties['show_ft_window'])

    def showSlot(self, prop, value):
        self.properties[prop] = value
        if prop == 'show_ft_window':
            self.ftWidthAndMin.roi.setVisible(value)
        csi.model.needReplot.emit(False, True, 'showSlot')

    @classmethod
    def cursorPositionCallback(cls, label, x, y):
        if len(csi.selectedItems) == 0:
            return '---'
        data = csi.selectedItems[0]

        if label == 'k':
            return x
        elif label == 'E':
            if not (hasattr(data, 'e') and hasattr(data, 'e0')):
                return '---'
            return data.e0 + x**2/xtr.eV2revA if x > 0 else '---'
        else:
            return y


class FTWidget(PropWidget):
    r"""
    The resulting Fourier transform (FT) is truncated at a selected maximum
    :math:`r` value, primarily for visualization purposes.

    The zero-frequency component of the FT can be removed by forcing the first
    integral of :math:`\chi(k) \cdot k^w` to vanish. This behavior is
    controlled by the checkbox "force FT(0)=0".

    BFT window
    ~~~~~~~~~~

    The Back Fourier Transform (BFT) window function can be defined either
    using the spin box controls or interactively through the range selection
    widget in the plot.

    .. note::

       The true maximum value of the FT window function equals 1. However,
       its *displayed* height is scaled to the vertical range of the data.
       This scaling may interfere with auto-zooming. In such cases, hide the
       window, perform auto-zoom, and then display the window again.

    """

    name = 'make FT'

    properties = {'show_negative': False, 'show_Re': False, 'show_Im': False,
                  'show_bft_window': True, 'ystep': 0.}

    extraLines = '-|ft|', 'ft.re', 'ft.im'
    plotParams = {
        'bftwindow': {'linewidth': 0.75, 'linestyle': '-',
                      'color': '#88888844'},
    }

    def __init__(self, parent=None, node=None):
        super().__init__(parent, node)
        plot = self.node.widget.plot
        layout = qt.QVBoxLayout()

        layoutMR = qt.QHBoxLayout()
        layoutMR.setContentsMargins(0, 0, 0, 0)
        labelRMax = qt.QLabel('r max')
        layoutMR.addWidget(labelRMax)
        rmax = qt.QDoubleSpinBox()
        rmax.setMinimum(0)
        rmax.setMaximum(40)
        rmax.setSingleStep(0.01)
        rmax.setDecimals(2)
        rmax.setAccelerated(True)
        self.registerPropWidget(rmax, 'r max', 'rmax')
        layoutMR.addWidget(rmax)
        layoutMR.addStretch()
        layout.addLayout(layoutMR)

        forceFT0 = qt.QCheckBox('force FT(0)=0')
        self.registerPropWidget(forceFT0, forceFT0.text(), 'forceFT0')
        layout.addWidget(forceFT0)

        self.checkBoxShowNegative = qt.QCheckBox('show negative part     ')
        self.checkBoxShowNegative.setChecked(self.properties['show_negative'])
        self.checkBoxShowNegative.toggled.connect(self.showNegativeSlot)
        layout.addWidget(self.checkBoxShowNegative)

        self.checkBoxShowRe = qt.QCheckBox('show FT.Re')
        self.checkBoxShowRe.setChecked(self.properties['show_Re'])
        self.checkBoxShowRe.toggled.connect(partial(self.showSlot, 'show_Re'))
        layout.addWidget(self.checkBoxShowRe)

        self.checkBoxShowIm = qt.QCheckBox('show FT.Im')
        self.checkBoxShowIm.setChecked(self.properties['show_Im'])
        self.checkBoxShowIm.toggled.connect(partial(self.showSlot, 'show_Im'))
        layout.addWidget(self.checkBoxShowIm)

        ftPanel = qt.QGroupBox(self)
        ftPanel.setFlat(False)
        ftPanel.setTitle('BFT window')
        ftPanel.setStyleSheet('QGroupBox[flat="false"] {font-weight: bold;}')

        # layoutFT = qt.QVBoxLayout()
        layoutFT = gco.QVBoxLayoutAbove()
        layoutFT.setContentsMargins(2, 0, 2, 2)

        checkBoxShowWindow = qt.QCheckBox('plot it', ftPanel)
        checkBoxShowWindow.setChecked(self.properties['show_bft_window'])
        checkBoxShowWindow.toggled.connect(
            partial(self.showSlot, 'show_bft_window'))
        layoutFT.addExtraWidget(checkBoxShowWindow)

        self.bftWindowKind = qt.QComboBox()
        self.bftWindowKind.addItems(uft.ft_windows[:-1])  # exclude Gaussian
        self.registerPropWidget(
            self.bftWindowKind, 'BFT window', 'bftWindowKind',
            compareWith=uft.ft_windows)
        self.bftWindowKind.currentIndexChanged.connect(self.updateBFTwindow)
        layoutFT.addWidget(self.bftWindowKind)

        self.bftWindowRange = SplitRangeWidget(
            self, plot, ('r min', 'r max'), [0, 25, 0.1, 2],
            [0, 25, 0.1, 2], 'BFT range', '#5500ff', [None, None])
        self.registerPropWidget(
            self.bftWindowRange, 'r-range', 'bftWindowRange')
        layoutFT.addWidget(self.bftWindowRange)
        self.bftWindowRange.setRangeVisible(self.properties['show_bft_window'])

        layoutDK = self.bftWindowRange.layout()
        self.wLabel = qt.QLabel('width')
        layoutDK.addWidget(self.wLabel, 3, 0, qt.Qt.AlignRight)
        self.wBox = qt.QDoubleSpinBox()
        self.wBox.setMinimum(0.0)
        self.wBox.setMaximum(10)
        self.wBox.setSingleStep(0.01)
        self.wBox.setDecimals(2)
        self.registerPropWidget(self.wBox, 'width', 'bftWindowWidth')
        layoutDK.addWidget(self.wBox, 3, 1)

        ftPanel.setLayout(layoutFT)
        layout.addWidget(ftPanel)
        layout.addStretch()
        self.setLayout(layout)

    def showNegativeSlot(self, value):
        self.properties['show_negative'] = value
        plot = self.node.widget.plot
        _, ymax = plot.getYAxis().getLimits()
        ylim = [-ymax, ymax] if value else [0, ymax]
        plot.getYAxis().setLimits(*ylim)
        csi.model.needReplot.emit(False, True, 'showNegativeSlot')

    def showSlot(self, prop, value):
        self.properties[prop] = value
        if self.bftWindowRange.roi is not None:
            self.bftWindowRange.roi.setVisible(value)
        if prop == 'show_Re' and len(csi.selectedItems) > 0:
            for item in csi.selectedItems:
                plotProps = item.plotProps[self.node.name]['ftr']
                plotProps['hidden'] = not value
        if prop == 'show_Im' and len(csi.selectedItems) > 0:
            for item in csi.selectedItems:
                plotProps = item.plotProps[self.node.name]['fti']
                plotProps['hidden'] = not value
        csi.model.needReplot.emit(False, True, 'showSlot')

    def extraSetUIFromData(self):
        if len(csi.selectedItems) == 0:
            return
        for item in csi.selectedItems:
            plotProps = item.plotProps[self.node.name]['ftr']
            plotProps['hidden'] = not self.properties['show_Re']
            plotProps = item.plotProps[self.node.name]['fti']
            plotProps['hidden'] = not self.properties['show_Im']

    def updateBFTwindow(self, ind):
        self.bftWindowRange.setVisible(ind > 0)
        if self.bftWindowRange.roi is not None:
            self.bftWindowRange.roi.setVisible(
                ind > 0 and self.properties['show_bft_window'])
            self.wLabel.setVisible(ind > 1)
            self.wBox.setVisible(ind > 1)

    def extraPlot(self):
        if len(csi.selectedItems) == 0:
            return
        data = csi.selectedItems[0]
        dtparams = data.transformParams

        plot = self.node.widget.plot
        ystep, iystep = None, 0
        try:
            ystep = self.properties['ystep']
        except Exception:
            ystep = None
        self.bftWindowRange.fromSpinBox(100)
        legend = 'BFT window'
        if hasattr(data, 'bftwindow') and self.properties['show_bft_window']:
            ymax = plot.getYAxis().getLimits()[1] if plot.maxAllY is None \
                else plot.maxAllY
            ymax *= RangeWidgetFTWidthAndMin.plotFactor
            curve = plot.getCurve(legend)
            if curve is None:
                plot.addCurve(
                    data.r, data.bftwindow*ymax, yaxis='left',
                    **self.plotParams['bftwindow'], legend=legend,
                    resetzoom=False)
            else:
                curve.setData(data.r, data.bftwindow*ymax)
            if self.bftWindowRange.roi is not None:
                self.bftWindowRange.roi.setVisible(True)
        else:
            plot.remove(legend, kind='curve')
            if self.bftWindowRange.roi is not None:
                self.bftWindowRange.roi.setVisible(False)

        for data in csi.allLoadedItems:
            if not self.node.widget.shouldPlotItem(data):
                for extraLine in self.extraLines:
                    legend = '{0}.{1}'.format(data.alias, extraLine)
                    plot.remove(legend, kind='curve')
                continue
            z = 1 if data in csi.selectedItems else 0
            if ystep is not None:
                dy = ystep*iystep
                iystep += 1
            else:
                dy = 0

            legend = '{0}.-|ft|'.format(data.alias)
            if self.properties['show_negative']:
                plotProps = dict(data.plotProps[self.node.name]['ft'])
                curve = plot.getCurve(legend)
                if curve is None:
                    plot.addCurve(
                        data.r, -data.ft+dy, color=data.color, z=z,
                        legend=legend, resetzoom=False, **plotProps)
                else:
                    curve.setData(data.r, -data.ft)
                    curve.setZValue(z)
            else:
                plot.remove(legend, kind='curve')

        data = csi.selectedItems[0]
        dtparams = data.transformParams
        kw = dtparams['kw']
        if kw == 1:
            skw = u'·k'
            skf = u'²'
        elif kw == 2:
            skw = u'·k²'
            skf = u'³'
        elif kw == 3:
            skw = u'·k³'
            skf = u'⁴'
        else:
            skw = u''
            skf = u'¹'
        plot.plotLeftYLabel = u'FT[χ'+skw+u'] (Å'+u"\u207B"+skf+u')'
        plot.setGraphYLabel(label=plot.plotLeftYLabel, axis='left')

    def extraPlotActionAfterTransform(self, props):
        if ChiWidget.properties['show_bft']:
            prevNodeInd = list(csi.nodes.keys()).index(self.node.name) - 1
            prevNodeName = list(csi.nodes.keys())[prevNodeInd]
            prevNode = csi.nodes[prevNodeName]
            if any(prop in props for prop in
                   ['rmax', 'forceFT0', 'bftWindowKind', 'bftWindowRange',
                    'bftWindowWidth']):
                prevNode.widget.transformWidgets[0].extraPlot()
