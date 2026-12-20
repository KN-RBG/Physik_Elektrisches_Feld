# 15 – Radiales Coulomb-Feld und Coulomb-Kraft

[Python-Datei herunterladen](https://raw.githubusercontent.com/KN-RBG/Physik_Elektrisches_Feld/main/simulationen/15_coulomb_feld_kraft/coulomb_feld_kraft.py)

## Untersuchungen

- Feld einer isolierten, leitenden Kugel im elektrostatischen Gleichgewicht: Ladung, Radius und Sondenposition variieren. Im Leiterinneren ist die Feldstärke null, außerhalb entspricht sie dem Feld einer Punktladung. An der Oberfläche wird der äußere Grenzwert benutzt.
- Kraft zwischen zwei idealen Punktladungen: beide Ladungen und Abstand verändern. Positive Radialkomponente bedeutet Abstoßung, negative Anziehung. Die Kräfte sind gleich groß und entgegengesetzt.
- Sonde bzw. zweite Ladung im Feldbild anklicken oder ziehen. Alle Parameter können per Schieberegler oder direkter Zahleneingabe (Dezimalkomma oder Dezimalpunkt) verändert werden.
- Diagramme: Feldstärke gegen Abstand, inverses Abstandsquadrat, Ladung oder Kugelradius; Kraft gegen Abstand, inverses Abstandsquadrat oder eine der beiden Ladungen.
- Feldlinien stellen die radiale Richtung qualitativ dar; Vektorpfeile sind nicht maßstäblich. Messwerttabelle mit Radialkomponente, kartesischen Komponenten und Betrag.

## Start

Python 3 mit tkinter, numpy, matplotlib und Pillow. Start mit `python coulomb_feld_kraft.py`, Selbsttest mit `python coulomb_feld_kraft.py --test`.

Sieben automatisierte Testgruppen einschließlich 400 zufälliger Modellfälle und Grafikrendering bestanden. Windows-Praxistest und HTML-Version folgen. Vergleich mit dem Gravitationsfeld als zusätzliche Unterrichtsidee; noch nicht integriert.
