# 05 – Elektrische Spannung und Überführungsarbeit

Kapitel 1.9, Skriptseiten 1-45–1-51 (Kursstufe).
[Python-Datei herunterladen](spannung_ueberfuehrungsarbeit.py). Benötigt Python 3, NumPy, Matplotlib und Tkinter. Start: `python spannung_ueberfuehrungsarbeit.py`.

## HTML

[Browser-Simulation starten](https://kn-rbg.github.io/Physik_Elektrisches_Feld/simulationen/05_spannung_ueberfuehrungsarbeit/). Eigenständige HTML-Datei ohne externe Bibliotheken; Wegpunkte und Endpunkte mit Maus oder Touch verschiebbar.

## Überführungsarbeit

Homogenes Feld in x-Richtung, Vorzeichen von Eₓ und q einstellbar. A und B mit Schiebereglern, direkten Zahlenfeldern oder Maus verschieben. Vier Wege (Gerade, rechtwinklig, Umweg über x_C, freier Weg), Fortschritt frei einstellbar. Freier Weg: Linksklick zwischen den Platten fügt einen Zwischenpunkt in der Reihenfolge von A nach B ein; Ziehen verschiebt den Punkt, Rechtsklick entfernt ihn. Zusätzlich Schaltflächen zum Entfernen des letzten Punkts oder aller Wegpunkte. A und B bleiben auch im freien Modus verschiebbar. Die Diagramme zeigen die kumulierte äußere Arbeit und Feldarbeit in Abhängigkeit von der tatsächlich zurückgelegten Weglänge sowie den Vergleich der Endwerte.

Vorzeichenkonvention: Δφ = φ_B − φ_A = −Eₓ Δx, W_ext = q Δφ bei quasistatischer Überführung, W_el = −W_ext und |U| = |Δφ|. Damit ist der Spannungsbetrag unabhängig von Ladung und Weg; bei q = 0 ist die Bestimmung aus W/q nicht möglich. Die Kräfte sind entgegengesetzt gleich groß. Die Punktladung beeinflusst das vorgegebene Feld nicht. Keine dynamische Teilchenbahn.

## Platten auseinanderziehen

Plattenabstand d = 2–20 cm, Referenzabstand d₀ = 10 cm, Anfangsspannung U₀ = 0,1–2 kV. Idealer luftgefüllter Plattenkondensator mit unveränderter Fläche und idealem Voltmeter. Bei Q konstant gilt E = E₀ und U/U₀ = d/d₀; bei U konstant gilt E/E₀ = Q/Q₀ = d₀/d. Umschaltbarer Quellenanschluss, Diagramme U(d), E(d) und Q(d)/Q₀ für beide Fälle mit markiertem Arbeitspunkt. Ladungszeichen sind schematisch; Randfelder werden vernachlässigt.

## Status

Python implementiert, 15 automatisierte Modell-, Eingabe- und simulierte Mausbedienungstests bestanden (`python spannung_ueberfuehrungsarbeit.py --test`), statische Darstellungen geprüft. HTML implementiert; 15 Modell-/Eingabetests sowie simulierte DOM-Bedienprüfungen bestanden; 100 numerische Python/HTML-Vergleichsfälle mit einer maximalen Abweichung unter 10⁻⁹. Browser-Praxistest des veröffentlichten Stands offen. Kein CSV-Export; Gewitter-Aufgaben verbleiben als optionale Unterrichtserweiterung.
