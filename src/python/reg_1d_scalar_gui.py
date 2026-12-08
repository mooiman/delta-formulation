#
# Programmer: Jan Mooiman
# email: jan.mooiman@outlook.com
#
import reg_1d_scalar
from PyQt6.QtWidgets import *


class DFTgui(QMainWindow):
    def __init__(self):
        QMainWindow.__init__(self)
        self.setWindowTitle('Regularization')

        # Main Widget
        widget = QWidget()
        self.setCentralWidget(widget)

        # Layout
        layout = QVBoxLayout()
        widget.setLayout(layout)

        # Horizontal layouts
        edit_layout = QGridLayout()

        # Quit button
        quit_button = QPushButton('Quit')
        quit_button.clicked.connect(app.exit)

        # Simulate System Button
        simulate_button = QPushButton('Run')
        simulate_button.clicked.connect(self.run)

        # Labels
        self.groupbox_1 = QGroupBox('Regularization parameters')

        # Line edit fields
        nrow = -1

        nrow += 1
        self.bath_label = QLabel(self)
        self.bath_label.setText('Bathymetry:')
        self.bath_combobox = QComboBox(self)
        self.bath_combobox.addItem("tanh + step", 0)  # current = 0
        self.bath_combobox.addItem("tanh + step (deeper)", 1)  # current = 1
        self.bath_combobox.addItem("Summer-winterbed", 9)  # current = 2
        self.bath_combobox.addItem("Frank Platzek", 2)  # current = 3
        self.bath_combobox.addItem("Interface problem", 8)  # current = 4
        self.bath_combobox.addItem("shoal: -10 [m] to -2.5 [m]", 3)  # current = 5
        self.bath_combobox.addItem("Weir", 4)  # current = 6
        self.bath_combobox.addItem("Step function", 5)  # current = 7
        self.bath_combobox.addItem("Constant", 6)  # current = 8
        self.bath_combobox.addItem("Boundary layers", 7)  # current = 9
        self.bath_combobox.addItem("Wiggle", 10)  # current = 10
        self.bath_combobox.addItem("Smooth step", 11)  # current = 11
        self.bath_combobox.addItem("Summer dike", 12)  # current = 12
        self.bath_combobox.addItem("Saw tooth", 13)  # current = 13
        self.bath_combobox.setCurrentIndex(9)

        self.bath_combobox.setToolTip("Several scalar profiles")
        edit_layout.addWidget(self.bath_label, nrow, 0)
        edit_layout.addWidget(self.bath_combobox, nrow, 1)

        nrow += 1
        self.lx_label = QLabel(self)
        self.lx_label.setText('Length')
        self.lx_edit = QLineEdit(self)
        self.lx_edit.setToolTip("")
        edit_layout.addWidget(self.lx_label, nrow, 0)
        edit_layout.addWidget(self.lx_edit, nrow, 1)
        self.lx_edit.setText("1000.")
        if (self.bath_combobox.currentIndex() == 5):
            self.lx_edit.setText("1500.")

        nrow += 1
        self.dx_label = QLabel(self)
        self.dx_label.setText('Dx:')
        self.dx_edit = QLineEdit(self)
        self.dx_edit.setToolTip("Dx > 0")
        edit_layout.addWidget(self.dx_label, nrow, 0)
        edit_layout.addWidget(self.dx_edit, nrow, 1)
        self.dx_edit.setText("20.")
        if (self.bath_combobox.currentIndex() == 5):
            self.dx_edit.setText("10.")
        if (self.bath_combobox.currentIndex() == 9):
            self.dx_edit.setText("40.")

        nrow += 1
        self.cpsi_label = QLabel(self)
        self.cpsi_label.setText('c_psi:')
        self.cpsi_edit = QLineEdit(self)
        self.cpsi_edit.setToolTip("c_psi")
        edit_layout.addWidget(self.cpsi_label, nrow, 0)
        edit_layout.addWidget(self.cpsi_edit, nrow, 1)
        self.cpsi_edit.setText("4.")

        nrow += 1
        self.step_left_label = QLabel(self)
        self.step_left_label.setText('Step left:')
        self.step_left_edit = QLineEdit(self)
        edit_layout.addWidget(self.step_left_label, nrow, 0)
        edit_layout.addWidget(self.step_left_edit, nrow, 1)
        self.step_left_edit.setText("0.1")
        if (self.bath_combobox.currentIndex() == 2):
            self.step_left_label.setText('Winterbed:')
            self.step_left_edit.setText("-4.0")
        if (self.bath_combobox.currentIndex() == 10):
            self.step_left_label.setText('---')
            self.step_left_edit.setText("0.0")
        if (self.bath_combobox.currentIndex() == 11):
            self.step_left_label.setText('Left:')
            self.step_left_edit.setText("0.0")

        nrow += 1
        self.step_right_label = QLabel(self)
        self.step_right_label.setText('Step right:')
        self.step_right_edit = QLineEdit(self)
        edit_layout.addWidget(self.step_right_label, nrow, 0)
        edit_layout.addWidget(self.step_right_edit, nrow, 1)
        self.step_right_edit.setText("1.0")
        if (self.bath_combobox.currentIndex() == 2):
            self.step_right_label.setText('Summerbed:')
            self.step_right_edit.setText("-0.5")
        if (self.bath_combobox.currentIndex() == 10):
            self.step_right_label.setText('---')
            self.step_right_edit.setText("0.0")
        if (self.bath_combobox.currentIndex() == 11):
            self.step_right_label.setText('Right:')
            self.step_right_edit.setText("1.0")

        # layout.addStretch()
        layout.addLayout(edit_layout)
        layout.addWidget(simulate_button)
        layout.addWidget(quit_button)

        self.bath_combobox.currentIndexChanged.connect(self.update_edit_text)

    def update_edit_text(self):
        self.step_left_label.setText('Step left:')
        self.step_right_label.setText('Step right:')
        self.lx_edit.setText("1000.")
        self.dx_edit.setText("20.")
        self.step_left_edit.setText("0.0")

        if (self.bath_combobox.itemData(self.bath_combobox.currentIndex()) == 0):
            self.lx_edit.setText("1000.")
            self.dx_edit.setText("40.")
            self.step_left_edit.setText("0.0")
        if (self.bath_combobox.itemData(self.bath_combobox.currentIndex()) == 1):
            self.lx_edit.setText("1000.")
            self.dx_edit.setText("40.")
            self.step_left_edit.setText("0.0")
        if (self.bath_combobox.itemData(self.bath_combobox.currentIndex()) == 2):
            self.lx_edit.setText("1000.")
            self.dx_edit.setText("20.")
            self.step_left_edit.setText("0.0")
        if (self.bath_combobox.itemData(self.bath_combobox.currentIndex()) == 3):
            self.lx_edit.setText("1500.")
            self.dx_edit.setText("10.")
            self.step_left_edit.setText("0.0")
        if (self.bath_combobox.itemData(self.bath_combobox.currentIndex()) == 4):
            self.lx_edit.setText("500.")
            self.dx_edit.setText("5.")
            self.step_left_edit.setText("0.0")
        if (self.bath_combobox.itemData(self.bath_combobox.currentIndex()) == 7):
            self.lx_edit.setText("1000.")
            self.dx_edit.setText("40.")
            self.step_left_edit.setText("0.0")
        if (self.bath_combobox.itemData(self.bath_combobox.currentIndex()) == 8):
            self.lx_edit.setText("1.")
            self.dx_edit.setText("0.04")
            self.step_left_edit.setText("0.0")
        if (self.bath_combobox.itemData(self.bath_combobox.currentIndex()) == 9):
            self.step_left_label.setText('Summerbed:')
            self.step_right_label.setText('Winterbed:')
            self.lx_edit.setText("1000.")
            self.dx_edit.setText("20.")
            self.step_left_edit.setText("-4.0")
            self.step_right_edit.setText("-0.5")
        if (self.bath_combobox.itemData(self.bath_combobox.currentIndex()) == 11):
            self.step_left_label.setText('Left:')
            self.step_right_label.setText('Right:')
            self.lx_edit.setText("1000.")
            self.dx_edit.setText("20.")
            self.step_left_edit.setText("0.0")
            self.step_right_edit.setText("1.0")

    def run(self):
        lx = self.lx_edit.text()
        dx = self.dx_edit.text()
        c_psi = self.cpsi_edit.text()
        step_left = self.step_left_edit.text()
        step_right = self.step_right_edit.text()
        bath = str(self.bath_combobox.itemData(self.bath_combobox.currentIndex()))

        reg_1d_scalar.main(bath, lx, dx, c_psi, step_left, step_right)


if __name__ == '__main__':
    app = QApplication([])
    app.setStyle('Fusion')

    interface = DFTgui()
    interface.setMinimumWidth(325)
    interface.move(5, 5)
    interface.show()
    app.exec()
