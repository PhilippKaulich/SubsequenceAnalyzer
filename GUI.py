# -*- coding: utf-8 -*-
"""
Graphical user interface of the Subsequence Analyzer.

Run with:  python GUI.py

@author: Philipp T. Kaulich
"""

import functools
import os
import sys
import traceback

import matplotlib
matplotlib.use("QtAgg")
import matplotlib.pyplot as plt  # noqa: E402

from PyQt5 import QtCore, QtGui, QtWidgets  # noqa: E402
from PyQt5.QtWidgets import (  # noqa: E402
    QComboBox, QFileDialog, QFrame, QGridLayout, QHBoxLayout, QLabel,
    QLineEdit, QMessageBox, QProgressBar, QPushButton, QVBoxLayout, QWidget)

import AnalyzeCleavageSites  # noqa: E402
import ReadProteoforms  # noqa: E402
from Settings import Settings  # noqa: E402
from MyPlots import create_cleavage_site_plot, truncations_pi_chart, \
    plot_methionin_cleaveage, plot_methionin_cleavaege_absolut, \
    subsequence_visualization  # noqa: E402


ROOT = os.path.dirname(os.path.abspath(__file__))
DEMO_FASTA = os.path.join(ROOT, "Datasets", "Ecoli_K12_UP000000625.fasta")
DEMO_PROTEOFORMS = os.path.join(ROOT, "Datasets", "Demo_ProSightResults.txt")
AUTO_DETECT = "Auto-detect"
ARROW = os.path.join(ROOT, "resources", "arrow_down.svg").replace("\\", "/")

STYLE = """
QWidget { font-family: "Segoe UI", "Helvetica Neue", Arial; font-size: 10pt;
          color: #1f2933; }
QMainWindow, #central { background: #f3f5f8; }
#title { font-size: 17pt; font-weight: 600; }
#subtitle { color: #6b7785; }
#card { background: #ffffff; border: 1px solid #dde2e8; border-radius: 10px; }
#cardTitle { font-size: 11pt; font-weight: 600; }
#hint, #fieldLabel { color: #6b7785; }
#summary { background: #f3f7fd; border: 1px solid #d5e2f5; border-radius: 8px;
           padding: 8px 10px; }
QLineEdit, QComboBox { background: #ffffff; border: 1px solid #c9d1db;
                       border-radius: 6px; padding: 5px 8px; min-height: 20px; }
QLineEdit[readOnly="true"] { background: #f8f9fb; }
QComboBox:focus, QLineEdit:focus { border-color: #2563eb; }
QComboBox::drop-down { border: none; width: 24px; }
QComboBox::down-arrow { image: url(ARROW); width: 12px; height: 12px; }
QComboBox:disabled { color: #a6afba; background: #f6f7f9; }
QPushButton { background: #ffffff; border: 1px solid #c9d1db; border-radius: 6px;
              padding: 6px 14px; min-height: 20px; }
QPushButton:hover { background: #eef3fb; border-color: #9db5dc; }
QPushButton:pressed { background: #dde8f8; }
QPushButton:disabled { color: #a6afba; background: #f6f7f9; border-color: #e1e5ea; }
QPushButton#primary { background: #2563eb; color: #ffffff; border: 1px solid #2563eb;
                      font-weight: 600; }
QPushButton#primary:hover { background: #1d4fd7; }
QPushButton#primary:disabled { background: #a9c0ef; border-color: #a9c0ef; }
QPushButton#link { border: none; background: transparent; color: #2563eb;
                   padding: 2px 4px; }
QPushButton#link:hover { text-decoration: underline; }
QProgressBar { border: none; background: #e3e8ef; border-radius: 3px; max-height: 6px; }
QProgressBar::chunk { background: #2563eb; border-radius: 3px; }
QStatusBar { background: #ffffff; border-top: 1px solid #dde2e8; color: #52606d; }
"""


def show_errors(method):
    """ Shows exceptions in a message box instead of crashing the GUI """
    @functools.wraps(method)
    def wrapper(self, *_signal_args):
        # Qt signals may pass extra arguments (e.g. 'checked'), ignore them
        try:
            return method(self)
        except Exception as e:
            traceback.print_exc()
            QMessageBox.critical(self, Settings.gui_title,
                                 "{}: {}".format(type(e).__name__, e))
    return wrapper


class Worker(QtCore.QObject):
    """ Runs a function in a background thread """
    finished = QtCore.pyqtSignal(object)
    failed = QtCore.pyqtSignal(str)

    def __init__(self, function):
        super().__init__()
        self.function = function

    def run(self):
        try:
            self.finished.emit(self.function())
        except Exception as e:
            traceback.print_exc()
            self.failed.emit("{}: {}".format(type(e).__name__, e))


def card(title, hint=None):
    frame = QFrame()
    frame.setObjectName("card")
    layout = QVBoxLayout(frame)
    layout.setContentsMargins(18, 14, 18, 16)
    layout.setSpacing(10)
    header = QHBoxLayout()
    label = QLabel(title)
    label.setObjectName("cardTitle")
    header.addWidget(label)
    header.addStretch()
    if hint:
        h = QLabel(hint)
        h.setObjectName("hint")
        header.addWidget(h)
    layout.addLayout(header)
    return frame, layout, header


def field_label(text):
    label = QLabel(text)
    label.setObjectName("fieldLabel")
    return label


class Ui(QtWidgets.QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("{} {}".format(Settings.gui_title, Settings.version))
        self.fasta_file = ""
        self.proteoform_file = ""
        self.analysis = None
        self.analysis_fasta_file = None
        self.potential_cleavage = None
        self.accession_proteoforms = {}
        self.truncations = None
        self.met_cleav = None
        self._thread = None
        self._build()
        self._update_state()
        self.resize(820, 640)
        self.show()

    # ---------- layout ----------
    def _build(self):
        central = QWidget()
        central.setObjectName("central")
        self.setCentralWidget(central)
        root = QVBoxLayout(central)
        root.setContentsMargins(22, 18, 22, 14)
        root.setSpacing(14)

        title = QLabel(Settings.gui_title)
        title.setObjectName("title")
        subtitle = QLabel("Analysis of proteoform termini and potential "
                          "cleavage sites in top-down proteomics data")
        subtitle.setObjectName("subtitle")
        head = QVBoxLayout()
        head.setSpacing(2)
        head.addWidget(title)
        head.addWidget(subtitle)
        root.addLayout(head)

        # --- 1 Input ---
        frame, layout, header = card("1  Input data")
        demo = QPushButton("Load demo data (E. coli)")
        demo.setObjectName("link")
        demo.setCursor(QtCore.Qt.PointingHandCursor)
        demo.clicked.connect(self.load_demo)
        header.addWidget(demo)

        grid = QGridLayout()
        grid.setHorizontalSpacing(10)
        grid.setVerticalSpacing(8)
        self.text_fasta_file = QLineEdit()
        self.text_fasta_file.setReadOnly(True)
        self.text_fasta_file.setPlaceholderText("Fasta file used for the database search")
        self.button_fasta_file = QPushButton("Browse…")
        self.button_fasta_file.clicked.connect(self.load_fasta_file)
        self.text_proteoform_file = QLineEdit()
        self.text_proteoform_file.setReadOnly(True)
        self.text_proteoform_file.setPlaceholderText(
            "ProSight PD export (.txt), sequence list or TopPIC table (.csv)")
        self.button_proteoform_file = QPushButton("Browse…")
        self.button_proteoform_file.clicked.connect(self.load_proteoform_file)
        grid.addWidget(field_label("Fasta file"), 0, 0)
        grid.addWidget(self.text_fasta_file, 0, 1)
        grid.addWidget(self.button_fasta_file, 0, 2)
        grid.addWidget(field_label("Proteoforms"), 1, 0)
        grid.addWidget(self.text_proteoform_file, 1, 1)
        grid.addWidget(self.button_proteoform_file, 1, 2)
        grid.setColumnStretch(1, 1)
        layout.addLayout(grid)

        options = QHBoxLayout()
        options.setSpacing(10)
        self.combobox_search = QComboBox()
        self.combobox_search.addItems([Settings.database_prosight,
                                       Settings.database_sequencelist,
                                       Settings.database_toppic])
        self.combobox_search.currentTextChanged.connect(self._update_state)
        self.combobox_pd_version = QComboBox()
        self.combobox_pd_version.addItems([AUTO_DETECT, "ProSight v4.2",
                                           "ProSight v4.1", "ProSight v4.0"])
        self.combobox_level = QComboBox()
        self.combobox_level.addItems([Settings.proteoform_level, Settings.prsm_level])
        self.combobox_level.setToolTip(
            "PrSMs Level weights every proteoform by its number of PrSMs")
        for text, widget in (("Format", self.combobox_search),
                             ("Version", self.combobox_pd_version),
                             ("Count", self.combobox_level)):
            box = QVBoxLayout()
            box.setSpacing(3)
            box.addWidget(field_label(text))
            box.addWidget(widget)
            options.addLayout(box, 1)
        layout.addLayout(options)

        run_row = QHBoxLayout()
        self.button_plot_database_analysis = QPushButton("Analyze fasta only")
        self.button_plot_database_analysis.setToolTip(
            "Theoretical cleavage sites (all dipeptides) of the fasta file")
        self.button_plot_database_analysis.clicked.connect(self.database_analysis)
        self.button_initialization = QPushButton("Run analysis")
        self.button_initialization.setObjectName("primary")
        self.button_initialization.clicked.connect(self.initialization)
        self.progress = QProgressBar()
        self.progress.setRange(0, 0)
        self.progress.setTextVisible(False)
        self.progress.hide()
        run_row.addWidget(self.progress, 1)
        run_row.addStretch()
        run_row.addWidget(self.button_plot_database_analysis)
        run_row.addWidget(self.button_initialization)
        layout.addLayout(run_row)
        root.addWidget(frame)

        # --- 2 Results ---
        frame, layout, _ = card("2  Results")
        self.summary = QLabel("Run the analysis to see results.")
        self.summary.setObjectName("summary")
        self.summary.setWordWrap(True)
        self.summary.setTextFormat(QtCore.Qt.RichText)
        layout.addWidget(self.summary)
        buttons = QHBoxLayout()
        buttons.setSpacing(8)
        self.result_buttons = []
        for text, slot in (("Potential cleavage", self.plot_potential_cleavage_site),
                           ("Truncations", self.plot_truncations),
                           ("Methionine excision", self.plot_methionine_cleavage),
                           ("Export CSV…", self.export_data)):
            b = QPushButton(text)
            b.clicked.connect(slot)
            buttons.addWidget(b, 1)
            self.result_buttons.append(b)
        layout.addLayout(buttons)
        root.addWidget(frame)

        # --- 3 Protein view ---
        frame, layout, _ = card("3  Proteoforms of a protein",
                                "accession · #proteoforms · #PrSMs")
        row = QHBoxLayout()
        self.combo_accessions = QComboBox()
        self.combo_accessions.setPlaceholderText("–")
        self.button_analyze_accession = QPushButton("Show")
        self.button_analyze_accession.clicked.connect(self.analyze_accession)
        row.addWidget(self.combo_accessions, 1)
        row.addWidget(self.button_analyze_accession)
        layout.addLayout(row)
        root.addWidget(frame)
        root.addStretch()

        self.statusBar().showMessage("Select a fasta file and a proteoform file, "
                                     "or load the demo data.")

    def _update_state(self, *_):
        busy = self._thread is not None
        prosight = self.combobox_search.currentText() == Settings.database_prosight
        self.combobox_pd_version.setEnabled(prosight and not busy)
        has_results = self.potential_cleavage is not None and not busy
        for b in self.result_buttons:
            b.setEnabled(has_results)
        self.combo_accessions.setEnabled(has_results and self.combo_accessions.count() > 0)
        self.button_analyze_accession.setEnabled(
            has_results and self.combo_accessions.count() > 0)
        self.button_initialization.setEnabled(not busy)
        self.button_plot_database_analysis.setEnabled(not busy)
        self.progress.setVisible(busy)

    # ---------- helpers ----------
    def _warn(self, text):
        QMessageBox.warning(self, Settings.gui_title, text)

    def _set_fasta(self, file_name):
        self.fasta_file = file_name
        self.text_fasta_file.setText(os.path.basename(file_name))
        self.text_fasta_file.setToolTip(file_name)

    def _set_proteoforms(self, file_name):
        self.proteoform_file = file_name
        self.text_proteoform_file.setText(os.path.basename(file_name))
        self.text_proteoform_file.setToolTip(file_name)

    def _get_analysis(self):
        """ Loads the fasta file only once per selected file """
        if not self.fasta_file:
            raise ValueError("Please select a fasta file first.")
        if self.analysis is None or self.analysis_fasta_file != self.fasta_file:
            self.analysis = AnalyzeCleavageSites.AnalyzeCleavageSites(self.fasta_file)
            self.analysis_fasta_file = self.fasta_file
        return self.analysis

    def _run_in_background(self, function, on_finished, message):
        self.statusBar().showMessage(message)
        self._thread = QtCore.QThread(self)
        self._worker = Worker(function)
        self._worker.moveToThread(self._thread)
        self._thread.started.connect(self._worker.run)
        self._worker.finished.connect(on_finished)
        self._worker.failed.connect(self._on_failed)
        self._worker.finished.connect(self._thread.quit)
        self._worker.failed.connect(self._thread.quit)
        self._thread.finished.connect(self._on_thread_done)
        self._update_state()
        self._thread.start()

    def _on_thread_done(self):
        self._thread.deleteLater()
        self._thread = None
        self._update_state()

    def _on_failed(self, message):
        self.statusBar().showMessage("Failed")
        QMessageBox.critical(self, Settings.gui_title, message)

    # ---------- input ----------
    def load_fasta_file(self):
        file_name = QFileDialog.getOpenFileName(
            self, 'Load Fasta File', os.path.dirname(self.fasta_file),
            Settings.fasta_file_filter, Settings.fasta_initialFilter)[0]
        if file_name:
            self._set_fasta(file_name)

    def load_proteoform_file(self):
        file_name = QFileDialog.getOpenFileName(
            self, 'Load Proteoform File', os.path.dirname(self.proteoform_file),
            Settings.proteoform_file_filter, Settings.proteoform_initialFilter)[0]
        if file_name:
            self._set_proteoforms(file_name)
            if file_name.lower().endswith(".csv") and \
                    self.combobox_search.currentText() == Settings.database_prosight:
                self.combobox_search.setCurrentText(Settings.database_sequencelist)

    def load_demo(self):
        if not os.path.exists(DEMO_FASTA) or not os.path.exists(DEMO_PROTEOFORMS):
            self._warn("Demo files not found in the Datasets folder.")
            return
        self._set_fasta(DEMO_FASTA)
        self._set_proteoforms(DEMO_PROTEOFORMS)
        self.combobox_search.setCurrentText(Settings.database_prosight)
        self.combobox_pd_version.setCurrentText(AUTO_DETECT)
        self.statusBar().showMessage("Demo data loaded – click 'Run analysis'.")

    # ---------- analysis ----------
    def initialization(self):
        if not self.fasta_file or not self.proteoform_file:
            self._warn("Please select a fasta file and a proteoform file first "
                       "(or load the demo data).")
            return
        level = self.combobox_level.currentText()
        database_search = self.combobox_search.currentText()
        pd_version = self.combobox_pd_version.currentText()
        proteoform_file = self.proteoform_file

        def work():
            a = self._get_analysis()
            r = ReadProteoforms.ReadProteoforms()
            subsequence, annotated = None, None
            if database_search == Settings.database_prosight:
                df = r.read_prosight_results(
                    proteoform_file,
                    pd_version=None if pd_version == AUTO_DETECT else pd_version)
                proteoforms = list(df[r.sequence])
                prsms = list(df[r.prsms])
                annotated = list(df[r.annotated_confidence])
                subsequence = list(df[r.subsequence_confidence])
            elif database_search == Settings.database_toppic:
                df = r.read_toppic_results(proteoform_file)
                proteoforms = sorted(set(df["cleanSeq"]))
                prsms = [1] * len(proteoforms)
            else:
                df = r.read_sequence_list(proteoform_file)
                proteoforms = list(df[Settings.database_sequence])
                prsms = list(df[Settings.database_prsms])
            result = a.find_subsequence_termini(
                proteoforms, prsms, subsequence, annotated, level,
                min_proteoforms_per_accession=2)
            return result, len(proteoforms), len(a.not_found), \
                getattr(r, "pd_version", None)

        self._run_in_background(work, self._on_analysis_finished,
                                "Running analysis…")

    def _on_analysis_finished(self, output):
        (cleavage, accession_proteoforms, truncations, met_cleav), \
            n_total, n_not_found, pd_version = output
        self.potential_cleavage = cleavage
        self.accession_proteoforms = accession_proteoforms
        self.truncations = truncations
        self.met_cleav = met_cleav

        items = sorted(
            ((acc, len(p), sum(x[3] for x in p)) for acc, (_, p)
             in accession_proteoforms.items()), key=lambda t: (-t[1], t[0]))
        self.combo_accessions.clear()
        for acc, n, n_prsms in items:
            self.combo_accessions.addItem("{}   ·   {} proteoforms   ·   {} PrSMs".format(
                acc, n, n_prsms), acc)
        if items:
            self.combo_accessions.setCurrentIndex(0)

        n_found = n_total - n_not_found
        n_events = int(cleavage.values.sum())
        nc, n, c, full = truncations
        lines = ["<b>{:,}</b> of {:,} proteoforms found in the fasta file".format(
            n_found, n_total)]
        if pd_version:
            lines[0] += " &nbsp;·&nbsp; {}".format(pd_version)
        lines.append("Potential cleavage events: <b>{:,}</b>".format(n_events))
        lines.append("Full length: <b>{}</b> &nbsp;·&nbsp; truncated N-term: <b>{}</b>"
                     " &nbsp;·&nbsp; C-term: <b>{}</b> &nbsp;·&nbsp; "
                     "N- and C-term: <b>{}</b>".format(full, n, c, nc))
        self.summary.setText("<br>".join(lines))
        self.statusBar().showMessage("Analysis finished")
        self._update_state()

        if n_total and n_found == 0:
            self._warn("None of the {} proteoforms was found in the fasta file.\n\n"
                       "Does the fasta file match the organism/database used for "
                       "the search?".format(n_total))
        elif n_total and n_not_found / n_total > 0.2:
            self._warn("{} of {} proteoforms were not found in the fasta file "
                       "(see console).".format(n_not_found, n_total))

    # ---------- plots ----------
    @show_errors
    def plot_potential_cleavage_site(self):
        if self.potential_cleavage.values.sum() == 0:
            self._warn("No potential cleavage events found.")
            return
        print(self.potential_cleavage)
        create_cleavage_site_plot(self.potential_cleavage)

    @show_errors
    def plot_truncations(self):
        if sum(self.truncations) == 0:
            self._warn("No proteoforms to display.")
            return
        print("Truncations [N- and C-term, N-term, C-term, Full length]:",
              self.truncations)
        truncations_pi_chart(self.truncations)

    @show_errors
    def plot_methionine_cleavage(self):
        met_cleav_absolut, met_cleav_ratio = \
            AnalyzeCleavageSites.AnalyzeCleavageSites.analyze_met_cleavage(self.met_cleav)
        if not met_cleav_absolut:
            self._warn("No proteoforms with (excised) start methionine found.")
            return
        plot_methionin_cleaveage(met_cleav_ratio)
        plot_methionin_cleavaege_absolut(met_cleav_absolut)

    def database_analysis(self):
        if not self.fasta_file:
            self._warn("Please select a fasta file first.")
            return
        self._run_in_background(
            lambda: self._get_analysis().analyze_aa_content_in_database(),
            self._on_database_finished, "Analyzing fasta file…")

    def _on_database_finished(self, df):
        self.statusBar().showMessage("Fasta analysis finished")
        create_cleavage_site_plot(df)

    @show_errors
    def analyze_accession(self):
        accession = self.combo_accessions.currentData()
        if not accession:
            return
        protein_sequence, proteoforms = self.accession_proteoforms[accession]
        subsequence_visualization(proteoforms, protein_sequence, accession)

    @show_errors
    def export_data(self):
        file_name = QFileDialog.getSaveFileName(
            self, 'Save results as', 'potential_cleavage_sites.csv',
            Settings.export_file_filter, Settings.export_initialFilter)[0]
        if not file_name:
            return
        self.potential_cleavage.to_csv(file_name)
        self.statusBar().showMessage("Saved " + file_name)
        print(file_name, "successfully saved")


def main():
    QtWidgets.QApplication.setAttribute(QtCore.Qt.AA_EnableHighDpiScaling, True)
    QtWidgets.QApplication.setAttribute(QtCore.Qt.AA_UseHighDpiPixmaps, True)
    app = QtWidgets.QApplication(sys.argv)
    app.setStyle("Fusion")
    app.setStyleSheet(STYLE.replace("ARROW", ARROW))
    plt.ion()  # plots do not block the GUI
    window = Ui()  # noqa: F841 (keep reference)
    sys.exit(app.exec_())


if __name__ == "__main__":
    main()
