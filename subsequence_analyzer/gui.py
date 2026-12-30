"""Graphical user interface. It only collects input and shows results; the work
is done by readers.py, analysis.py and plots.py."""

import functools
import logging
import sys
from pathlib import Path

import matplotlib
from PyQt5 import QtCore, QtWidgets
from PyQt5.QtWidgets import (
    QCheckBox, QComboBox, QFileDialog, QFrame, QGridLayout, QHBoxLayout, QLabel,
    QLineEdit, QMessageBox, QProgressBar, QPushButton, QVBoxLayout, QWidget)

from . import __version__, plots
from .analysis import (
    C_TERM, FULL_LENGTH, N_AND_C_TERM, N_TERM, analyze, count_dipeptides)
from .cli import save_tables
from .readers import FORMATS, read_fasta, read_proteoforms

log = logging.getLogger(__name__)

TITLE = "Subsequence Analyzer"
AUTO_DETECT = "Auto-detect"
PACKAGE = Path(__file__).resolve().parent
DATASETS = PACKAGE.parent / "Datasets"
DEMO_FASTA = DATASETS / "Ecoli_K12_UP000000625.fasta"
DEMO_PROTEOFORMS = DATASETS / "Demo_ProSightResults.txt"
FASTA_FILTER = "Fasta files (*.fasta *.fa *.faa);;All files (*)"
PROTEOFORM_FILTER = "Proteoform tables (*.txt *.csv *.tsv);;All files (*)"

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
QComboBox::down-arrow { image: url(@ARROW@); width: 12px; height: 12px; }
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
    """Show exceptions of a slot in a message box."""
    @functools.wraps(method)
    def wrapper(self, *_signal_args):  # Qt may pass e.g. the 'checked' state
        try:
            return method(self)
        except Exception as error:
            log.exception("%s failed", method.__name__)
            QMessageBox.critical(self, TITLE, str(error))
    return wrapper


class Worker(QtCore.QThread):
    """Runs function(progress) in the background."""
    progress = QtCore.pyqtSignal(int, int)
    succeeded = QtCore.pyqtSignal(object)
    failed = QtCore.pyqtSignal(str)

    def __init__(self, function, parent):
        super().__init__(parent)
        self.function = function

    def run(self):
        try:
            self.succeeded.emit(self.function(self.progress.emit))
        except Exception as error:
            log.exception("Analysis failed")
            self.failed.emit(str(error))


def styled_label(text, name):
    label = QLabel(text)
    label.setObjectName(name)
    return label


def button(text, slot, name=None, tooltip=None):
    widget = QPushButton(text)
    widget.clicked.connect(slot)
    if name:
        widget.setObjectName(name)
    if tooltip:
        widget.setToolTip(tooltip)
    return widget


class MainWindow(QtWidgets.QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle(f"{TITLE} {__version__}")
        self.proteins = {}
        self.proteins_path = None   # file self.proteins was read from
        self.result = None
        self.worker = None

        central = QWidget()
        central.setObjectName("central")
        self.setCentralWidget(central)
        self.root = QVBoxLayout(central)
        self.root.setContentsMargins(22, 18, 22, 14)
        self.root.setSpacing(14)
        self.root.addWidget(styled_label(TITLE, "title"))
        self.root.addWidget(styled_label("Analysis of proteoform termini and potential "
                                         "cleavage sites in top-down proteomics data",
                                         "subtitle"))
        self._build_input()
        self._build_results()
        self._build_protein_view()
        self.root.addStretch()
        self.statusBar().showMessage("Select a fasta file and a proteoform file.")
        self._update_state()
        self.resize(820, 640)

    # ---------- layout ----------
    def _add_card(self, title, header_widget=None):
        frame = QFrame()
        frame.setObjectName("card")
        layout = QVBoxLayout(frame)
        layout.setContentsMargins(18, 14, 18, 16)
        layout.setSpacing(10)
        header = QHBoxLayout()
        header.addWidget(styled_label(title, "cardTitle"))
        header.addStretch()
        if header_widget:
            header.addWidget(header_widget)
        layout.addLayout(header)
        self.root.addWidget(frame)
        return layout

    def _build_input(self):
        demo = None
        if DEMO_FASTA.exists() and DEMO_PROTEOFORMS.exists():
            demo = button("Load demo data (E. coli)", self.load_demo, "link")
        layout = self._add_card("1  Input data", demo)

        self.fasta_path = QLineEdit(placeholderText="Fasta file used for the database search")
        self.proteoform_path = QLineEdit(
            placeholderText="ProSight PD export, sequence list or TopPIC table")
        grid = QGridLayout()
        grid.setSpacing(8)
        for row, (text, field, slot) in enumerate((
                ("Fasta file", self.fasta_path, self.browse_fasta),
                ("Proteoforms", self.proteoform_path, self.browse_proteoforms))):
            grid.addWidget(styled_label(text, "fieldLabel"), row, 0)
            grid.addWidget(field, row, 1)
            grid.addWidget(button("Browse…", slot), row, 2)
        self.format = QComboBox()
        self.format.addItems([AUTO_DETECT, *FORMATS])
        self.weight_by_prsms = QCheckBox("Weight cleavage sites by number of PrSMs")
        options = QHBoxLayout()
        options.addWidget(self.format)
        options.addSpacing(12)
        options.addWidget(self.weight_by_prsms)
        options.addStretch()
        grid.addWidget(styled_label("Format", "fieldLabel"), 2, 0)
        grid.addLayout(options, 2, 1, 1, 2)
        layout.addLayout(grid)

        self.progress = QProgressBar(textVisible=False)
        self.fasta_button = button("Analyze fasta only", self.run_fasta_analysis,
                                   tooltip="All theoretical cleavage sites of the fasta file")
        self.run_button = button("Run analysis", self.run_analysis, "primary")
        row = QHBoxLayout()
        row.addWidget(self.progress, 1)
        row.addStretch()
        row.addWidget(self.fasta_button)
        row.addWidget(self.run_button)
        layout.addLayout(row)

    def _build_results(self):
        layout = self._add_card("2  Results")
        self.summary = styled_label("", "summary")
        self.summary.setWordWrap(True)
        layout.addWidget(self.summary)
        self.result_buttons = [
            button("Potential cleavage", self.show_cleavage_sites),
            button("Truncations", self.show_truncations),
            button("Methionine excision", self.show_methionine_excision),
            button("Export CSV…", self.export)]
        row = QHBoxLayout()
        for widget in self.result_buttons:
            row.addWidget(widget, 1)
        layout.addLayout(row)

    def _build_protein_view(self):
        layout = self._add_card("3  Proteoforms of a protein")
        self.accessions = QComboBox()
        self.protein_button = button("Show", self.show_protein)
        row = QHBoxLayout()
        row.addWidget(self.accessions, 1)
        row.addWidget(self.protein_button)
        layout.addLayout(row)

    def _update_state(self):
        busy = self.worker is not None
        has_result = self.result is not None and not busy
        self.run_button.setEnabled(not busy)
        self.fasta_button.setEnabled(not busy)
        self.progress.setVisible(busy)
        for widget in self.result_buttons:
            widget.setEnabled(has_result)
        for widget in (self.accessions, self.protein_button):
            widget.setEnabled(has_result and self.accessions.count() > 0)
        if self.result is None:
            self.summary.setText("Run the analysis to see results.")

    # ---------- input ----------
    def _browse(self, field, title, file_filter):
        path = QFileDialog.getOpenFileName(self, title, field.text(), file_filter)[0]
        if path:
            field.setText(path)

    def browse_fasta(self):
        self._browse(self.fasta_path, "Select fasta file", FASTA_FILTER)

    def browse_proteoforms(self):
        self._browse(self.proteoform_path, "Select proteoform file", PROTEOFORM_FILTER)

    def load_demo(self):
        self.fasta_path.setText(str(DEMO_FASTA))
        self.proteoform_path.setText(str(DEMO_PROTEOFORMS))
        self.format.setCurrentText(AUTO_DETECT)
        self.statusBar().showMessage("Demo data loaded, click 'Run analysis'.")

    @staticmethod
    def _path(field, description):
        text = field.text().strip().strip('"')
        if not text:
            raise ValueError(f"Please select a {description} first.")
        return text

    # ---------- background work ----------
    def _start(self, function, on_success, message):
        self.statusBar().showMessage(message)
        self.progress.setRange(0, 0)
        self.worker = Worker(function, self)
        self.worker.progress.connect(self._on_progress)
        self.worker.succeeded.connect(on_success)
        self.worker.failed.connect(self._on_failure)
        self.worker.finished.connect(self._on_finished)
        self._update_state()
        self.worker.start()

    def _on_progress(self, done, total):
        self.progress.setRange(0, total)
        self.progress.setValue(done)

    def _on_failure(self, message):
        self.statusBar().showMessage("Failed")
        QMessageBox.critical(self, TITLE, message)

    def _on_finished(self):
        self.worker.deleteLater()
        self.worker = None
        self._update_state()

    def closeEvent(self, event):
        if self.worker is not None:
            self.worker.wait()
        super().closeEvent(event)

    def _load_proteins(self, path):
        """Read the fasta file, unless it is the one already loaded."""
        if self.proteins_path != path:
            self.proteins = read_fasta(path)
            self.proteins_path = path
        return self.proteins

    @show_errors
    def run_analysis(self):
        fasta = self._path(self.fasta_path, "fasta file")
        proteoforms = self._path(self.proteoform_path, "proteoform file")
        file_format = self.format.currentText()
        weight_by_prsms = self.weight_by_prsms.isChecked()

        def work(progress):
            table = read_proteoforms(
                proteoforms, None if file_format == AUTO_DETECT else file_format)
            result = analyze(table, self._load_proteins(fasta), weight_by_prsms, progress)
            return result, table.attrs

        self.result = None      # never show old results for new input
        self.accessions.clear()
        self._start(work, self._on_result, "Running analysis…")

    def _on_result(self, output):
        self.result, attrs = output
        for row in self.result.proteins().itertuples():
            self.accessions.addItem(f"{row.accession}   ·   {row.proteoforms} proteoforms"
                                    f"   ·   {row.prsms} PrSMs", row.accession)
        r = self.result
        found = r.total - len(r.not_found)
        source = " ".join(filter(None, (attrs["format"], attrs.get("prosight_version"))))
        self.summary.setText(
            f"<b>{found:,}</b> of {r.total:,} proteoforms found in the fasta file"
            f" &nbsp;·&nbsp; {source}<br>"
            f"Potential cleavage events: <b>{int(r.cleavage_sites.to_numpy().sum()):,}</b><br>"
            f"Full length: <b>{r.truncations[FULL_LENGTH]:,}</b> &nbsp;·&nbsp; truncated at "
            f"N-term: <b>{r.truncations[N_TERM]:,}</b>, C-term: <b>{r.truncations[C_TERM]:,}</b>, "
            f"both: <b>{r.truncations[N_AND_C_TERM]:,}</b>")
        self.statusBar().showMessage("Analysis finished")
        if len(r.not_found) > 0.2 * r.total:
            QMessageBox.warning(
                self, TITLE, f"{len(r.not_found)} of {r.total} proteoforms were not found in "
                "the fasta file.\n\nDoes it match the database used for the search?")

    @show_errors
    def run_fasta_analysis(self):
        fasta = self._path(self.fasta_path, "fasta file")
        self._start(lambda _progress: count_dipeptides(self._load_proteins(fasta)),
                    self._on_dipeptides, "Analyzing fasta file…")

    def _on_dipeptides(self, counts):
        self.statusBar().showMessage("Fasta analysis finished")
        plots.plot_cleavage_sites(counts, "Theoretical cleavage sites").show()

    # ---------- output ----------
    @show_errors
    def show_cleavage_sites(self):
        plots.plot_cleavage_sites(self.result.cleavage_sites).show()

    @show_errors
    def show_truncations(self):
        plots.plot_truncations(self.result.truncations).show()

    @show_errors
    def show_methionine_excision(self):
        plots.plot_methionine_excision(self.result.methionine_excision).show()

    @show_errors
    def show_protein(self):
        accession = self.accessions.currentData()
        proteoforms = self.result.proteoforms_of(accession)
        protein = self.proteins[accession]
        plots.plot_proteoforms(proteoforms, protein, accession).show()
        plots.plot_termini(proteoforms, protein, accession).show()

    @show_errors
    def export(self):
        folder = QFileDialog.getExistingDirectory(self, "Select folder for the csv files")
        if folder:
            paths = save_tables(self.result, folder)
            self.statusBar().showMessage(f"{len(paths)} csv files saved in {folder}")


def create_app():
    app = QtWidgets.QApplication.instance()
    if app is None:
        QtWidgets.QApplication.setAttribute(QtCore.Qt.AA_EnableHighDpiScaling, True)
        QtWidgets.QApplication.setAttribute(QtCore.Qt.AA_UseHighDpiPixmaps, True)
        app = QtWidgets.QApplication(sys.argv)
    app.setStyle("Fusion")
    app.setStyleSheet(STYLE.replace("@ARROW@", (PACKAGE / "arrow_down.svg").as_posix()))
    return app


def main():
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    matplotlib.use("QtAgg")
    app = create_app()
    window = MainWindow()
    window.show()
    sys.exit(app.exec_())
