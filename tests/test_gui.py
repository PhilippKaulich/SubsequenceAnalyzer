import os

import pytest

pytest.importorskip("PyQt5.QtWidgets", exc_type=ImportError)
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

from subsequence_analyzer import gui  # noqa: E402


def test_demo_run(monkeypatch):
    messages = []
    for kind in ("critical", "warning"):
        monkeypatch.setattr(gui.QMessageBox, kind, lambda *args: messages.append(args[-1]))
    app = gui.create_app()
    window = gui.MainWindow()

    window.run_analysis()
    assert messages == ["Please select a fasta file first."]

    window.load_demo()
    window.run_analysis()
    worker = window.worker
    assert worker.wait(60000)
    for _ in range(3):
        app.processEvents()
    assert messages[1:] == []
    assert window.worker is None
    assert "<b>738</b> of 739" in window.summary.text()
    assert window.accessions.count() > 0
    assert all(b.isEnabled() for b in window.result_buttons)
