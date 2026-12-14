# -*- coding: utf-8 -*-
__author__ = "Konstantin Klementiev"
__date__ = "17 Apr 2026"

import argparse

import os
import sys
top = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
if top not in sys.path:
    sys.path.append(top)

import parseq.core.singletons as csi  # analysis:ignore


def main(projectFile=None, withTestData=True, withGUI=True, theme=None):
    import parseq_XAS as myapp
    import parseq.core.save_restore as csr  # after myapp import

    myapp.make_pipeline(withGUI)

    if projectFile:
        csr.load_project(projectFile)
    elif withTestData:
        myapp.load_test_data()

    if withGUI:
        for node in list(csi.nodes.values())[0:3]:
            # node.includeFilters = ['*.h5', '*.dat', '*.fio']
            node.includeFilters = ['*.dat', '*.txt', '*.fio']
            node.excludeFilters = ['*.h5']

        from silx.gui import qt
        from parseq.gui.mainWindow import MainWindowParSeq, setPalette
        qtArgs = ["--disable-gpu"]  # has to be set for morph-browser users

        app = qt.QApplication(qtArgs)

        if theme:
            app.setStyle("Fusion")
            setPalette(app, theme)

        mainWindow = MainWindowParSeq(tabPos=qt.QTabWidget.North)
        mainWindow.show()
        if projectFile or withTestData:
            csi.model.selectItems()

        sys.exit(app.exec_())
    else:
        import matplotlib.pyplot as plt

        plt.figure()
        plt.xlabel('k (Å$^{-1}$)')
        plt.ylabel(u'χ·k² (Å$^{-2}$)')
        for data in csi.dataRootItem.get_items():
            plt.plot(data.k, data.chi, label=data.alias)
        plt.legend(ncol=2)

        plt.figure()
        plt.xlabel('r (Å)')
        plt.ylabel('|FT|')
        for data in csi.dataRootItem.get_items():
            plt.plot(data.r, data.ft, label=data.alias)
        plt.gca().set_xlim(0, None)
        plt.gca().set_ylim(0, None)
        plt.legend()

        plt.show()


def run():
    parser = argparse.ArgumentParser(description="starter of parseq_XAS")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("-t", "--test", action="store_true",
                       help="load test data defined in XAS_tests.py")
    group.add_argument("-p", "--projectFile", metavar='NNN.pspj',
                       help="load a .pspj project file")
    parser.add_argument("-v", "--verbosity", type=int, default=0,
                        help="verbosity level for diagnostic purpose, "
                        "int 0 (default) to 50")
    parser.add_argument("-nG", "--noGUI", action="store_true",
                        help="start the data pipeline without GUI")
    parser.add_argument("-b", "--plotBackend", metavar='backend_name',
                        help="plot backend used by silx, either matplotlib"
                        " (set by default) or opengl")
    parser.add_argument("-c", "--colorTheme", metavar='theme_name',
                        help="GUI color theme: dark, light, none (default)")
    args = parser.parse_args()

    if args.plotBackend:
        csi.plotBackend = args.plotBackend
    csi.DEBUG_LEVEL = args.verbosity

    main(projectFile=args.projectFile, withTestData=args.test,
         withGUI=not args.noGUI, theme=args.colorTheme)


if __name__ == '__main__':
    run()
