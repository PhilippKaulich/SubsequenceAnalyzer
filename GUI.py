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

from PyQt5 import QtWidgets, QtCore, uic
from PyQt5.QtWidgets import QWidget, QFileDialog, QTextEdit, QVBoxLayout, \
    QMessageBox

import AnalyzeCleavageSites
import ReadProteoforms
from Settings import Settings
from MyPlots import create_cleavage_site_plot, truncations_pi_chart, \
    plot_methionin_cleaveage, plot_methionin_cleavaege_absolut, \
    subsequence_visualization


UI_FILE = os.path.join(os.path.dirname(os.path.abspath(__file__)), "GUI.ui")


def show_errors(method):
    """ Shows exceptions in a message box instead of crashing the GUI """
    @functools.wraps(method)
    def wrapper(self, *_signal_args):
        # Qt signals may pass extra arguments (e.g. 'checked'), ignore them
        try:
            return method(self)
        except Exception as e:
            traceback.print_exc()
            QtWidgets.QApplication.restoreOverrideCursor()
            QMessageBox.critical(self, Settings.gui_title,
                                 "{}: {}".format(type(e).__name__, e))
    return wrapper


class Ui(QtWidgets.QMainWindow):
    def __init__(self):
        super().__init__()
        uic.loadUi(UI_FILE, self)
        self.setWindowTitle(Settings.gui_title)
        self.fasta_file = ""
        self.proteoform_file = ""
        self.analysis = None
        self.analysis_fasta_file = None
        self.potential_cleavage = None
        self.accession_proteoforms = {}
        self.truncations = None
        self.met_cleav = None
        self.show()

    # ---------- helpers ----------
    def _warn(self, text):
        QMessageBox.warning(self, Settings.gui_title, text)

    def _initialized(self):
        if self.potential_cleavage is None:
            self._warn("Please run 'Initialization' first.")
            return False
        return True

    def _get_analysis(self):
        """ Loads the fasta file only once per selected file """
        if not self.fasta_file:
            raise ValueError("Please select a fasta file first.")
        if self.analysis is None or self.analysis_fasta_file != self.fasta_file:
            self.analysis = AnalyzeCleavageSites.AnalyzeCleavageSites(self.fasta_file)
            self.analysis_fasta_file = self.fasta_file
        return self.analysis

    # ---------- slots (connected in GUI.ui) ----------
    def load_fasta_file(self):
        file_name = QFileDialog.getOpenFileName(
            self, caption='Load Fasta File', directory='',
            filter=Settings.fasta_file_filter,
            initialFilter=Settings.fasta_initialFilter)[0]
        if file_name:
            self.fasta_file = file_name
            self.text_fasta_file.setText(os.path.basename(file_name))

    def load_proteoform_file(self):
        file_name = QFileDialog.getOpenFileName(
            self, caption='Load Proteoform File', directory='',
            filter=Settings.proteoform_file_filter,
            initialFilter=Settings.proteoform_initialFilter)[0]
        if file_name:
            self.proteoform_file = file_name
            self.text_proteoform_file.setText(os.path.basename(file_name))

    def change_level(self):
        print("Level:", self.combobox_level.currentText())

    @show_errors
    def initialization(self):
        if not self.fasta_file or not self.proteoform_file:
            self._warn("Please select a fasta file and a proteoform file first.")
            return
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.WaitCursor)
        level = self.combobox_level.currentText()
        a = self._get_analysis()
        r = ReadProteoforms.ReadProteoforms()
        database_search = self.combobox_search.currentText()
        subsequence, annotated = None, None
        if database_search == Settings.database_prosight:
            pd_version = self.combobox_pd_version.currentText()
            print("PD version:", pd_version)
            df = r.read_prosight_results(self.proteoform_file, pd_version=pd_version)
            proteoforms = list(df[r.sequence])
            prsms = list(df[r.prsms])
            annotated = list(df[r.annotated_confidence])
            subsequence = list(df[r.subsequence_confidence])
        elif database_search.lower() == Settings.database_toppic.lower():
            df = r.read_toppic_results(self.proteoform_file)
            proteoforms = sorted(set(df["cleanSeq"]))
            prsms = [1] * len(proteoforms)
        elif database_search == Settings.database_sequencelist:
            df = r.read_sequence_list(self.proteoform_file)
            proteoforms = list(df[Settings.database_sequence])
            prsms = list(df[Settings.database_prsms])
        else:
            raise ValueError("Unknown input format: " + database_search)

        self.potential_cleavage, self.accession_proteoforms, self.truncations, \
            self.met_cleav = a.find_subsequence_termini(
                proteoforms, prsms, subsequence, annotated, level)

        self.combo_accessions.clear()
        items = []
        for acc, (_, proteoform_list) in self.accession_proteoforms.items():
            n_prsms = sum(p[3] for p in proteoform_list)
            items.append("{}\t{}\t{}".format(acc, len(proteoform_list), n_prsms))
        self.combo_accessions.addItems(items)
        QtWidgets.QApplication.restoreOverrideCursor()
        print("Initialization finished")

    @show_errors
    def plot_potential_cleavage_site(self):
        if not self._initialized():
            return
        print(self.potential_cleavage)
        create_cleavage_site_plot(self.potential_cleavage)

    @show_errors
    def plot_truncations(self):
        if not self._initialized():
            return
        print("Truncations [N- and C-term, N-term, C-term, Full length]:",
              self.truncations)
        truncations_pi_chart(self.truncations)

    @show_errors
    def plot_methionine_cleavage(self):
        if not self._initialized():
            return
        met_cleav_absolut, met_cleav_ratio = \
            AnalyzeCleavageSites.AnalyzeCleavageSites.analyze_met_cleavage(self.met_cleav)
        if not met_cleav_absolut:
            self._warn("No proteoforms with (excised) start methionine found.")
            return
        plot_methionin_cleaveage(met_cleav_ratio)
        plot_methionin_cleavaege_absolut(met_cleav_absolut)

    @show_errors
    def database_analysis(self):
        QtWidgets.QApplication.setOverrideCursor(QtCore.Qt.WaitCursor)
        df = self._get_analysis().analyze_aa_content_in_database()
        QtWidgets.QApplication.restoreOverrideCursor()
        create_cleavage_site_plot(df)

    @show_errors
    def analyze_accession(self):
        if not self._initialized():
            return
        if not self.combo_accessions.currentText():
            self._warn("No accession with enough proteoforms available.")
            return
        accession = self.combo_accessions.currentText().split("\t")[0]
        protein_sequence, proteoforms = self.accession_proteoforms[accession]
        if len(proteoforms) > 1:
            subsequence_visualization(proteoforms, protein_sequence, accession)

    @show_errors
    def export_data(self):
        if not self._initialized():
            return
        file_name = QFileDialog.getSaveFileName(
            self, caption='Save results as', directory='',
            filter=Settings.export_file_filter,
            initialFilter=Settings.export_initialFilter)[0]
        if not file_name:
            return
        self.potential_cleavage.to_csv(file_name)
        print(file_name, "successfully saved")

    def show_about(self):
        self.w = ResultWindow()
        self.w.textedit.setText(Settings.about)
        self.w.show()


class ResultWindow(QWidget):
    def __init__(self):
        super().__init__()
        self.setFixedSize(640, 480)
        self.setWindowTitle("")
        layout = QVBoxLayout()
        self.textedit = QTextEdit()
        layout.addWidget(self.textedit)
        self.setLayout(layout)


def main():
    # enable scaling high DPI mode
    QtWidgets.QApplication.setAttribute(QtCore.Qt.AA_EnableHighDpiScaling, True)
    app = QtWidgets.QApplication(sys.argv)
    window = Ui()  # noqa: F841 (keep reference)
    sys.exit(app.exec_())


if __name__ == "__main__":
    main()
