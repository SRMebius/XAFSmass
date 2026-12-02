# -*- coding: utf-8 -*-
"""Solid-pellet XAS calculator using the supplied XCOM cross-section database."""

import math
import json
import platform
import re
import sys
import ctypes
from pathlib import Path

import numpy as np
from matplotlib.backends.backend_qt5agg import FigureCanvasQTAgg
from matplotlib.backends.backend_qt5 import NavigationToolbar2QT
from matplotlib.figure import Figure
from PyQt5 import uic
from PyQt5.QtCore import Qt, PYQT_VERSION_STR, QT_VERSION_STR
from PyQt5.QtGui import QDoubleValidator, QIcon
from PyQt5.QtWidgets import (
    QApplication, QAbstractSpinBox, QComboBox, QDoubleSpinBox, QFormLayout, QGroupBox,
    QDialogButtonBox, QHBoxLayout, QLabel, QLineEdit, QMainWindow, QMessageBox, QPushButton,
    QSplitter, QTextEdit, QVBoxLayout, QWidget, QDialog,
)


ATOMIC_MASS = {
    "H": 1.008, "He": 4.0026, "Li": 6.94, "Be": 9.0122, "B": 10.81,
    "C": 12.011, "N": 14.007, "O": 15.999, "F": 18.998, "Ne": 20.180,
    "Na": 22.990, "Mg": 24.305, "Al": 26.982, "Si": 28.085, "P": 30.974,
    "S": 32.06, "Cl": 35.45, "Ar": 39.948, "K": 39.098, "Ca": 40.078,
    "Ti": 47.867, "V": 50.942, "Cr": 51.996, "Mn": 54.938, "Fe": 55.845,
    "Co": 58.933, "Ni": 58.693, "Cu": 63.546, "Zn": 65.38, "Ga": 69.723,
    "Ge": 72.630, "As": 74.922, "Se": 78.971, "Br": 79.904, "Rb": 85.468,
    "Sr": 87.62, "Y": 88.906, "Zr": 91.224, "Nb": 92.906, "Mo": 95.95,
    "Ag": 107.868, "Cd": 112.414, "In": 114.818, "Sn": 118.710,
    "Sb": 121.760, "Te": 127.60, "I": 126.904, "Cs": 132.905,
    "Ba": 137.327, "W": 183.84, "Pt": 195.084, "Au": 196.967,
    "Hg": 200.592, "Pb": 207.2, "Bi": 208.980,
}
XCOM_CACHE = {}
MATERIALS_FILE = Path(__file__).with_name("materials.json")
ICON_FILE = Path(__file__).with_name("xafsmass_icon.ico")
SVG_ICON_FILE = Path(__file__).with_name("xafsmass_icon.svg")
DEFAULT_MATERIALS = {
    "compounds": [{"name": "Iron(III) oxide", "formula": "Fe2O3", "density_g_cm3": 5.24}],
    "diluents": [{"name": "Boron nitride", "formula": "BN", "density_g_cm3": 2.10}],
}


def application_icon():
    """Return the native Windows icon, falling back to the SVG source."""
    return QIcon(str(ICON_FILE if ICON_FILE.exists() else SVG_ICON_FILE))


def set_windows_app_user_model_id():
    """Give the GUI a stable taskbar identity when launched from a console."""
    if sys.platform == "win32":
        ctypes.windll.shell32.SetCurrentProcessExplicitAppUserModelID(
            "XAFSmass.Calculator"
        )


def parse_formula(formula):
    formula = formula.strip()
    tokens = re.findall(r"([A-Z][a-z]?)(\d*)", formula)
    if not tokens or "".join(a + b for a, b in tokens) != formula:
        raise ValueError(f"Formula '{formula}' is unsupported. Use e.g. Fe2O3 or BN.")
    counts = {}
    for symbol, number in tokens:
        if symbol not in ATOMIC_MASS:
            raise ValueError(f"Atomic mass for {symbol} is not in the built-in table.")
        count = int(number or "1")
        if count <= 0:
            raise ValueError("Element counts in a formula must be positive integers.")
        counts[symbol] = counts.get(symbol, 0) + count
    return counts


def formula_mass_fraction(counts, element):
    if element not in counts:
        raise ValueError(f"{element} does not appear in the compound formula.")
    molar_mass = sum(ATOMIC_MASS[s] * n for s, n in counts.items())
    return ATOMIC_MASS[element] * counts[element] / molar_mass


class AddMaterialDialog(QDialog):
    def __init__(self, kind, parent=None):
        super().__init__(parent)
        uic.loadUi(str(Path(__file__).with_name("xafsmass_material_entry.ui")), self)
        self.setWindowIcon(application_icon())
        self.setWindowTitle("Add New " + ("Compound" if kind == "compound" else "Diluent"))
        self.formula.setPlaceholderText("e.g., Fe2O3" if kind == "compound" else "e.g., BN")
        self.density.setValidator(QDoubleValidator(0.000001, 1000000.0, 6, self.density))
        self.buttonBox.accepted.connect(self._save)
        self.buttonBox.rejected.connect(self.reject)
        self.material = None

    def _save(self):
        formula = self.formula.text().strip()
        try:
            name = self.name.text().strip()
            parse_formula(formula)
            density = float(self.density.text().strip())
            if not name:
                raise ValueError("Please enter the English name.")
            if density <= 0:
                raise ValueError("Density must be greater than zero.")
        except ValueError as exc:
            QMessageBox.warning(self, "Invalid material", str(exc))
            return
        self.material = {"name": name, "formula": formula, "density_g_cm3": density}
        self.accept()


class AttenuationCanvas(FigureCanvasQTAgg):
    def __init__(self, parent=None):
        # A compact landscape canvas; avoid tight_layout's repeated work during
        # every toolbar redraw (pan/zoom triggers many redraws).
        self.figure = Figure(figsize=(7.2, 4.6), dpi=100)
        self.axes = self.figure.add_subplot(111)
        self.figure.subplots_adjust(left=0.12, right=0.98, bottom=0.13, top=0.90)
        self.current_tables = None
        self.edge_energy_keV = None
        super().__init__(self.figure)
        self.setParent(parent)
        self.setMaximumHeight(500)

    def plot_elements(self, tables, edge_energy_keV, x_scale="log", y_scale="log"):
        self.current_tables = tables
        self.edge_energy_keV = edge_energy_keV
        ax = self.axes
        ax.clear()
        ax.set_xscale(x_scale)
        ax.set_yscale(y_scale)
        for symbol, table in tables.items():
            # Keep interactive redraws light, while preserving duplicate edge
            # rows and their neighboring points so the absorption jump remains.
            stride = max(1, int(math.ceil(len(table) / 700)))
            keep = set(range(0, len(table), stride))
            repeated = np.flatnonzero(np.diff(table[:, 0]) == 0)
            for idx in repeated:
                keep.update((max(0, idx - 1), idx, idx + 1))
            indices = np.fromiter(sorted(i for i in keep if i < len(table)), dtype=int)
            ax.plot(table[indices, 0], table[indices, 6], linewidth=1.25,
                    antialiased=False, label=f"{symbol} total")
        ax.axvline(edge_energy_keV, color="#b33b2e", linestyle="--",
                   linewidth=1.4, label=f"Absorption edge {edge_energy_keV:g} keV")
        ax.set_xlabel("Photon energy (keV)")
        ax.set_ylabel("Mass attenuation coefficient μ/ρ (cm²/g)")
        ax.set_title("Elemental mass attenuation coefficients (XCOM)")
        ax.grid(True, which="major", alpha=0.2)
        ax.legend(fontsize=9)
        self.draw_idle()


class XASCalculator(QMainWindow):
    def __init__(self):
        super().__init__()
        self.setWindowTitle("XAFSmass")
        self.setFixedSize(1200, 665)
        self.last_output = ""
        self._last_active_mass_g = None
        self.materials = self._load_materials()
        self._build_ui()

    @staticmethod
    def _load_materials():
        if not MATERIALS_FILE.exists():
            MATERIALS_FILE.write_text(json.dumps(DEFAULT_MATERIALS, indent=2), encoding="utf-8")
        try:
            data = json.loads(MATERIALS_FILE.read_text(encoding="utf-8"))
            data.setdefault("compounds", [])
            data.setdefault("diluents", [])
            return data
        except (OSError, json.JSONDecodeError) as exc:
            raise RuntimeError(f"Could not read material library {MATERIALS_FILE}: {exc}") from exc

    def _save_materials(self):
        MATERIALS_FILE.write_text(
            json.dumps(self.materials, indent=2, ensure_ascii=False), encoding="utf-8"
        )

    @staticmethod
    def _spin(value, minimum, maximum, decimals):
        box = QDoubleSpinBox()
        box.setButtonSymbols(QAbstractSpinBox.NoButtons)
        box.setRange(minimum, maximum)
        box.setDecimals(decimals)
        box.setValue(value)
        box.setSingleStep(0.1 if decimals < 3 else 0.01)
        return box

    @staticmethod
    def _readonly():
        field = QLabel("—")
        field.setMinimumWidth(120)
        field.setStyleSheet("padding: 3px 4px; color: #202a33;")
        return field

    def _build_ui(self):
        uic.loadUi(str(Path(__file__).with_name("xafsmass_calculator.ui")), self)
        self.setWindowIcon(application_icon())
        # Lock direct text entry but keep the spinbox buttons enabled for stepping.
        self.relative_density.setReadOnly(False)
        self.relative_density.lineEdit().setReadOnly(True)
        self.relative_density.setButtonSymbols(QAbstractSpinBox.UpDownArrows)
        self.relative_density.setRange(10, 100)
        self.relative_density.setSingleStep(10)
        self.relative_density.setDecimals(0)
        self.compound.lineEdit().setPlaceholderText("e.g., Fe2O3")
        self.compound_density.setValidator(QDoubleValidator(0.000001, 1000000.0, 6, self.compound_density))
        self.edge_energy.setValidator(QDoubleValidator(0.000001, 1000000.0, 6, self.edge_energy))
        self._populate_compound_choices()
        self.compound.activated[str].connect(self._select_compound_preset)
        self.diluent_formula.currentTextChanged.connect(self._set_diluent)
        self.calculate_button.clicked.connect(self.calculate)
        self.output_button.clicked.connect(self.show_output)
        self.about_button.clicked.connect(self.show_about)
        self.quit_button.clicked.connect(self.close)
        self.canvas = AttenuationCanvas(self.rightPanel)
        self.toolbar = NavigationToolbar2QT(self.canvas, self.rightPanel)
        self.toolbar.setMaximumHeight(30)
        self.x_scale_combo = QComboBox(self.toolbar)
        self.x_scale_combo.addItem("Log X", "log")
        self.x_scale_combo.addItem("Linear X", "linear")
        self.x_scale_combo.setMaximumWidth(76)
        self.y_scale_combo = QComboBox(self.toolbar)
        self.y_scale_combo.addItem("Log Y", "log")
        self.y_scale_combo.addItem("Linear Y", "linear")
        self.y_scale_combo.setMaximumWidth(76)
        self.replot_button = QPushButton("Replot", self.toolbar)
        self.replot_button.setMaximumHeight(24)
        self.toolbar.addSeparator()
        self.toolbar.addWidget(self.x_scale_combo)
        self.toolbar.addWidget(self.y_scale_combo)
        self.toolbar.addWidget(self.replot_button)
        self.x_scale_combo.currentIndexChanged.connect(self._replot_graph)
        self.y_scale_combo.currentIndexChanged.connect(self._replot_graph)
        self.replot_button.clicked.connect(self._replot_graph)
        self.plotLayout.addWidget(self.toolbar)
        self.plotLayout.addWidget(self.canvas, 1)
        self.relative_density.valueChanged.connect(self._refresh_density_display)
        self.sample_area.valueChanged.connect(self._area_changed)
        self.pellet_diameter.valueChanged.connect(self._diameter_changed)
        self._populate_diluent_choices()
        self._set_diluent(self.diluent_formula.currentText())

    def _set_diluent(self, choice):
        if choice == "Add New…":
            self._add_material("diluent")
            return
        has_diluent = choice != "None"
        self.relative_density.setEnabled(has_diluent)
        self.sample_thickness.setEnabled(has_diluent)
        if not has_diluent:
            self.relative_density.setValue(100.0)
        _, density = self._selected_diluent()
        self.diluent_density.setText(f"{density:g}" if density else "—")
        self._refresh_density_display()

    def _select_compound_preset(self, preset):
        if preset == "Add New…":
            self._add_material("compound")
            return
        item = next((m for m in self.materials["compounds"] if m["name"] == preset), None)
        if item:
            self.compound.setEditText(item["formula"])
            self.compound_density.setText(f"{item['density_g_cm3']:g}")

    def _populate_compound_choices(self, selected=""):
        self.compound.blockSignals(True)
        self.compound.clear()
        names = sorted((m["name"] for m in self.materials["compounds"]), key=str.casefold)
        self.compound.addItems(names)
        self.compound.addItem("Add New…")
        self.compound.setCurrentIndex(-1)
        self.compound.setEditText(selected)
        self.compound.blockSignals(False)

    def _populate_diluent_choices(self, selected="Boron nitride"):
        self.diluent_formula.blockSignals(True)
        self.diluent_formula.clear()
        self.diluent_formula.addItem("None")
        names = sorted((m["name"] for m in self.materials["diluents"]), key=str.casefold)
        self.diluent_formula.addItems(names)
        self.diluent_formula.addItem("Add New…")
        index = self.diluent_formula.findText(selected)
        self.diluent_formula.setCurrentIndex(index if index >= 0 else (1 if names else 0))
        self.diluent_formula.blockSignals(False)

    def _selected_diluent(self):
        choice = self.diluent_formula.currentText()
        if choice == "None" or choice == "Add New…":
            return "", 0.0
        item = next((m for m in self.materials["diluents"] if m["name"] == choice), None)
        if item is None:
            return "", 0.0
        density = float(item["density_g_cm3"])
        if not math.isfinite(density) or density <= 0:
            raise ValueError("Diluent density must be a finite number greater than zero.")
        return item["formula"], density

    def _add_material(self, kind):
        chooser = AddMaterialDialog(kind, self)
        if chooser.exec_() != QDialog.Accepted or chooser.material is None:
            if kind == "compound":
                self._populate_compound_choices()
            else:
                default_diluent = self.materials["diluents"][0]["name"] if self.materials["diluents"] else "None"
                self._populate_diluent_choices(default_diluent)
                self._set_diluent(default_diluent)
            return
        key = "compounds" if kind == "compound" else "diluents"
        material = chooser.material
        if any(item["formula"] == material["formula"] for item in self.materials[key]):
            QMessageBox.information(self, "Already saved", f"{material['formula']} is already in the material list.")
            if kind == "compound":
                self._populate_compound_choices()
                self._select_compound_preset(material["name"])
            else:
                self._populate_diluent_choices(material["name"])
                self._set_diluent(material["name"])
            return
        self.materials[key].append(material)
        try:
            self._save_materials()
        except OSError as exc:
            self.materials[key].pop()
            QMessageBox.critical(self, "Save failed", f"Could not save {MATERIALS_FILE}: {exc}")
            return
        if kind == "compound":
            self._populate_compound_choices()
            self._select_compound_preset(material["name"])
        else:
            self._populate_diluent_choices(material["name"])
            self._set_diluent(material["name"])

    @staticmethod
    def _number_input(placeholder):
        field = QLineEdit()
        field.setPlaceholderText(placeholder)
        field.setValidator(QDoubleValidator(0.000001, 1000000.0, 6, field))
        return field

    def _area_changed(self, area):
        self.pellet_diameter.blockSignals(True)
        self.pellet_diameter.setValue(20.0 * math.sqrt(area / math.pi))
        self.pellet_diameter.blockSignals(False)

    def _diameter_changed(self, diameter):
        self.sample_area.blockSignals(True)
        self.sample_area.setValue(math.pi * (diameter / 20.0) ** 2)
        self.sample_area.blockSignals(False)

    @staticmethod
    def _load_xcom(symbol):
        folder = Path(__file__).with_name("XCOMmuDB")
        path = Path(folder) / f"{symbol}.XCOM"
        if not path.exists():
            path = Path(folder) / f"{symbol}.xcom"
        if not path.exists():
            raise FileNotFoundError(f"XCOM data file not found for {symbol}: {path}")
        cache_key = str(path.resolve())
        cached = XCOM_CACHE.get(cache_key)
        if cached is not None:
            return cached
        table = np.loadtxt(path, skiprows=1)
        if table.ndim != 2 or table.shape[1] < 7:
            raise ValueError(f"Unexpected XCOM table structure: {path}")
        table[:, 0] *= 1000.0  # MeV -> keV, following CrossSection.py
        XCOM_CACHE[cache_key] = table
        return table

    def _diluent_density_value(self):
        return self._selected_diluent()[1]

    @staticmethod
    def _input_float(field, label):
        text = field.text().strip()
        if not text:
            raise ValueError(f"Please enter {label}.")
        value = float(text)
        if not math.isfinite(value) or value <= 0:
            raise ValueError(f"{label.capitalize()} must be a finite number greater than zero.")
        return value

    @staticmethod
    def _edge_coeff(table, energy_keV, side):
        """Select the closest tabulated coefficient on the requested edge side."""
        energies, coefficients = table[:, 0], table[:, 6]
        # XCOM usually stores an edge as two adjacent rows at the same energy.
        # Allow for eV-to-keV floating-point conversion and user rounding.
        tolerance = max(1e-7, abs(energy_keV) * 1e-7)
        exact = np.flatnonzero(np.abs(energies - energy_keV) <= tolerance)
        if exact.size > 1:
            index = int(exact[0] if side == "pre" else exact[-1])
            return float(coefficients[index]), float(energies[index])
        if exact.size == 1:
            edge_index = int(exact[0])
            index = edge_index - 1 if side == "pre" else edge_index + 1
            if index < 0 or index >= len(energies):
                raise ValueError(f"No XCOM data point on the {side}-edge side of {energy_keV:g} keV.")
            return float(coefficients[index]), float(energies[index])

        # If the requested edge does not exactly match a tabulated edge, use
        # the nearest tabulated energy below/above it rather than interpolating
        # across a possible absorption discontinuity.
        low = int(np.searchsorted(energies, energy_keV, side="left"))
        lower, upper = low - 1, low
        if lower < 0 or upper >= len(energies):
            raise ValueError(f"Absorption edge {energy_keV:g} keV is outside the XCOM table.")
        index = lower if side == "pre" else upper
        return float(coefficients[index]), float(energies[index])

    @staticmethod
    def _interpolate_coeff(table, energy_keV):
        """Log-log interpolate smooth non-absorbing-element background values."""
        energies, coefficients = table[:, 0], table[:, 6]
        low = int(np.searchsorted(energies, energy_keV, side="left"))
        if low == 0 or low >= len(energies):
            raise ValueError(f"Energy {energy_keV:g} keV is outside the XCOM table.")
        x0, x1 = energies[low - 1], energies[low]
        y0, y1 = coefficients[low - 1], coefficients[low]
        if x1 <= x0 or y0 <= 0 or y1 <= 0:
            return float(y0)
        f = (math.log(energy_keV) - math.log(x0)) / (math.log(x1) - math.log(x0))
        return math.exp(math.log(y0) + f * (math.log(y1) - math.log(y0)))

    @staticmethod
    def _formula_mu(counts, elemental_mu):
        molar_mass = sum(ATOMIC_MASS[s] * n for s, n in counts.items())
        return sum(ATOMIC_MASS[s] * n / molar_mass * elemental_mu[s]
                   for s, n in counts.items())

    def calculate(self):
        try:
            active_formula = self.compound.currentText().strip()
            element = self.element.text().strip()
            active_counts = parse_formula(active_formula)
            element_fraction = formula_mass_fraction(active_counts, element)
            diluent_formula, diluent_density = self._selected_diluent()
            has_diluent = bool(diluent_formula)
            diluent_counts = parse_formula(diluent_formula) if has_diluent else {}
            elements = set(active_counts) | set(diluent_counts)
            tables = {s: self._load_xcom(s) for s in sorted(elements)}
            compound_density = self._input_float(self.compound_density, "compound density")
            edge_eV = self._input_float(self.edge_energy, "absorption edge energy")
            edge_keV = edge_eV / 1000.0
            edge_pre_mu, edge_pre_energy = self._edge_coeff(tables[element], edge_keV, "pre")
            edge_post_mu, edge_post_energy = self._edge_coeff(tables[element], edge_keV, "post")
            mu_pre = {s: self._interpolate_coeff(t, edge_keV) for s, t in tables.items()}
            mu_post = dict(mu_pre)
            mu_pre[element] = edge_pre_mu
            mu_post[element] = edge_post_mu

            elem_delta = mu_post[element] - mu_pre[element]
            if elem_delta <= 0:
                raise ValueError("XCOM did not return a positive absorption jump for this element and edge.")
            edge_step = self.edge_step.value()
            area = self.sample_area.value()
            active_mass = area * edge_step / (elem_delta * element_fraction)
            relative = self.relative_density.value() / 100.0 if has_diluent else 1.0
            target_thickness_cm = self.sample_thickness.value() * 1e-4

            if has_diluent:
                target_solid_volume = area * target_thickness_cm * relative
                remaining_volume = target_solid_volume - active_mass / compound_density
                if remaining_volume < 0:
                    raise ValueError("Target edge step needs more compound volume than the requested pellet can hold.")
                diluent_mass = remaining_volume * diluent_density
            else:
                diluent_mass = 0.0

            total_mass = active_mass + diluent_mass
            compound_fraction = active_mass / total_mass
            concentration = compound_fraction * 100.0
            element_fraction_mixture = active_mass * element_fraction / total_mass * 100.0
            areal_density = total_mass / area
            mu_active_pre = self._formula_mu(active_counts, mu_pre)
            mu_active_post = self._formula_mu(active_counts, mu_post)
            if has_diluent:
                mu_dil_pre = self._formula_mu(diluent_counts, mu_pre)
                mu_dil_post = self._formula_mu(diluent_counts, mu_post)
            else:
                mu_dil_pre = mu_dil_post = 0.0
            mu_mix_pre = compound_fraction * mu_active_pre + (1 - compound_fraction) * mu_dil_pre
            mu_mix_post = compound_fraction * mu_active_post + (1 - compound_fraction) * mu_dil_post
            tau_pre, tau_post = mu_mix_pre * areal_density, mu_mix_post * areal_density
            transmission_pre, transmission_post = math.exp(-tau_pre), math.exp(-tau_post)

            true_material_volume = active_mass / compound_density
            if has_diluent:
                true_material_volume += diluent_mass / diluent_density
            theoretical_thickness_um = true_material_volume / area * 1e4
            estimated_actual_thickness_um = theoretical_thickness_um / relative
            calculated_edge_step = element_fraction * elem_delta * active_mass / area
            pellet_area = math.pi * (self.pellet_diameter.value() / 20) ** 2
            if not has_diluent:
                self.relative_density.setValue(100.0)
                self.sample_thickness.setValue(theoretical_thickness_um)
            thickness_description = (
                f"Target sample thickness: {self.sample_thickness.value():.3f} μm"
                if has_diluent else
                f"Calculated theoretical thickness: {theoretical_thickness_um:.3f} μm"
            )

            self.result_compound_mass.setText(f"{active_mass * 1000:.3f}")
            self.result_diluent_mass.setText(f"{diluent_mass * 1000:.3f}")
            self.result_concentration.setText(f"{concentration:.3f}")
            self.result_total_mass.setText(f"{total_mass * 1000:.3f}")
            self.result_transmission_before.setText(f"{transmission_pre * 100:.2f}%")
            self.result_transmission_after.setText(f"{transmission_post * 100:.2f}%")
            self.result_element_mass_fraction.setText(f"{element_fraction_mixture:.4f}")
            self._last_active_mass_g = active_mass
            self._refresh_density_display()
            self.canvas.plot_elements(
                tables,
                edge_keV,
                self.x_scale_combo.currentData(),
                self.y_scale_combo.currentData(),
            )

            self.last_output = f"""XAS SOLID PELLET CALCULATION DETAILS
------------------------------------------------------------
INPUT
------------------------------------------------------------
Compound formula: {active_formula}
Compound density: {compound_density:.4f} g/cm³
Absorbing element: {element}
Absorption edge: {edge_eV:.3f} eV ({edge_keV:.6f} keV)
Sample area: {area:.5f} cm²
Pellet diameter: {self.pellet_diameter.value():.3f} mm
Diluent formula: {diluent_formula or '(none)'}
Diluent density: {self.diluent_density.text()} g/cm³
Relative density: {relative*100:.2f}%, {self.mixed_density_display.text()}
{thickness_description}
Target element edge step: {edge_step:.5f}

XCOM ELEMENTAL MASS ATTENUATION COEFFICIENTS
------------------------------------------------------------
Values at the selected edge energy; μ/ρ in cm²/g
Element       Before edge       After edge        Difference
""" + "".join(f"{s:<12}{mu_pre[s]:>14.5f}{mu_post[s]:>17.5f}{mu_post[s]-mu_pre[s]:>16.5f}\n" for s in sorted(elements)) + f"""
Target-element XCOM rows selected: pre {edge_pre_energy:.6f} keV; post {edge_post_energy:.6f} keV

ELEMENT MASS FRACTION AND EDGE STEP
------------------------------------------------------------
Element mass fraction in {active_formula}: {element_fraction*100:.5f}%
Element mass fraction in complete mixture: {element_fraction_mixture:.5f} wt%
Calculated element edge step: {calculated_edge_step:.5f}
Active compound mass: {active_mass*1000:.5f} mg
Diluent mass: {diluent_mass*1000:.5f} mg
Compound mass concentration: {concentration:.5f}%
Element mass fraction in mixture: {element_fraction_mixture:.5f} wt%
Total mass: {total_mass*1000:.5f} mg
Areal density: {areal_density:.7f} g/cm²
Theoretical thickness (solid material, no pores): {theoretical_thickness_um:.3f} μm
Estimated actual thickness at entered relative density: {estimated_actual_thickness_um:.3f} μm

MIXTURE ATTENUATION AND TOTAL ABSORPTION
------------------------------------------------------------
Active compound μ/ρ before / after: {mu_active_pre:.5f} / {mu_active_post:.5f} cm²/g
Diluent μ/ρ before / after: {mu_dil_pre:.5f} / {mu_dil_post:.5f} cm²/g
Mixture μ/ρ before / after: {mu_mix_pre:.5f} / {mu_mix_post:.5f} cm²/g
Before-edge optical depth τ: {tau_pre:.5f}; transmission {transmission_pre*100:.3f}%; absorbed {(1-transmission_pre)*100:.3f}%
After-edge optical depth τ: {tau_post:.5f}; transmission {transmission_post*100:.3f}%; absorbed {(1-transmission_post)*100:.3f}%

Calculation notes:
- Element edge step: Δμt = (m_element/A) × elemental Δ(μ/ρ).
- The diluent mass fills the requested pellet volume after applying relative density.
- Total absorption is reported as optical depth τ=μt, plus equivalent transmission and absorbed fraction.
- Sample area is used in the calculations; pellet diameter is shown as a geometry cross-check.
- XCOM table values do not include cell/window absorption or chemical-state XANES fine structure.
"""
            self.output_button.setEnabled(True)
        except Exception as exc:
            QMessageBox.critical(self, "Calculation error", str(exc))

    def _refresh_density_display(self, *_):
        if self._last_active_mass_g is None:
            return
        try:
            relative = self.relative_density.value() / 100.0
            compound_density = self._input_float(self.compound_density, "compound density")
            active_volume = self._last_active_mass_g / compound_density
            diluent_formula, diluent_density = self._selected_diluent()
            if diluent_formula:
                capacity = (self.sample_area.value()
                            * self.sample_thickness.value() * 1e-4 * relative)
                diluent_mass = max(
                    0.0,
                    (capacity - active_volume) * diluent_density,
                )
                total_mass = self._last_active_mass_g + diluent_mass
                w_active = self._last_active_mass_g / total_mass
                w_diluent = diluent_mass / total_mass
                theoretical_density = 1.0 / (
                    w_active / compound_density
                    + w_diluent / diluent_density
                )
            else:
                theoretical_density = compound_density
            pellet_density = theoretical_density * relative
            self.mixed_density_display.setText(f"{pellet_density:.3f} g/cm³")
        except (ValueError, ZeroDivisionError):
            self.mixed_density_display.setText("— g/cm³")

    def show_output(self):
        if not self.last_output:
            return
        dialog = uic.loadUi(str(Path(__file__).with_name("xafsmass_output.ui")))
        dialog.setWindowIcon(application_icon())
        dialog.outputText.setPlainText(self.last_output)
        dialog.closeButton.clicked.connect(dialog.close)
        dialog.setModal(False)
        dialog.show()
        self._output_dialog = dialog

    def _replot_graph(self, *_):
        if self.canvas.current_tables is None:
            return
        self.canvas.plot_elements(
            self.canvas.current_tables,
            self.canvas.edge_energy_keV,
            self.x_scale_combo.currentData(),
            self.y_scale_combo.currentData(),
        )

    def show_about(self):
        dialog = QDialog(self)
        dialog.setWindowTitle("About XAFSmass")
        dialog.setWindowIcon(application_icon())
        dialog.setFixedSize(460, 310)
        layout = QVBoxLayout(dialog)
        layout.setContentsMargins(24, 20, 24, 16)
        info = QLabel(
            "<b style='font-size:14pt'>XAFSmass v0.9</b><br><br>"
            "XAFS sample mass and transmission calculator.<br><br>"
            "<b>AXSL, Advanced X-ray Spectroscopy Laboratory</b><br>"
            "Zhang Kaiyu, ShanghaiTech University, China<br><br>"
            "Free and open-source software under the MIT License.<br>"
            "Available on GitHub:<br>"
            "<a href='https://github.com/SRMebius'>"
            "https://github.com/SRMebius</a><br><br>"
            "Your system:<br>"
            f"&nbsp;&nbsp;• {platform.system()} {platform.release()}<br>"
            f"&nbsp;&nbsp;• Python {platform.python_version()}<br>"
            f"&nbsp;&nbsp;• Qt {QT_VERSION_STR} / PyQt {PYQT_VERSION_STR}"
        )
        info.setTextFormat(Qt.RichText)
        info.setOpenExternalLinks(True)
        info.setWordWrap(True)
        layout.addWidget(info, 1)
        buttons = QDialogButtonBox(QDialogButtonBox.Ok, parent=dialog)
        buttons.accepted.connect(dialog.accept)
        layout.addWidget(buttons)
        dialog.exec_()


if __name__ == "__main__":
    set_windows_app_user_model_id()
    app = QApplication(sys.argv)
    app.setWindowIcon(application_icon())
    window = XASCalculator()
    window.show()
    sys.exit(app.exec_())
