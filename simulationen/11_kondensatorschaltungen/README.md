# 11 – Reihen- und Parallelschaltung von Kondensatoren

Kursstufe, Skriptkapitel 1.13.

[Python-Datei herunterladen](https://raw.githubusercontent.com/KN-RBG/Physik_Elektrisches_Feld/main/simulationen/11_kondensatorschaltungen/kondensatorschaltungen.py)

[HTML-Simulation starten](https://kn-rbg.github.io/Physik_Elektrisches_Feld/simulationen/11_kondensatorschaltungen/simulation.html)

[QR-Code (SVG)](https://kn-rbg.github.io/Physik_Simulationen/assets/qr/kondensatorschaltungen.svg)

## Bedienung

- Zwei bis vier Kondensatoren, Reihen- und Parallelschaltung sowie zwei gemischte Schaltungen (drei bis vier Kondensatoren).
- Kapazitäten 1–100 µF und Quellenspannung 0–100 V; Schieberegler und direkte Eingabefelder (Komma oder Punkt).
- Schaltbild mit zuschaltbaren Plattenladungszeichen, Ersatzschaltung und Berechnungsformeln; Tabelle mit Teilspannungen und Ladungsbeträgen.
- Umschaltbares Balkendiagramm für Kapazität, Spannung oder Ladung mit Gesamtwert als Referenz.
- Übungsmodus: zufällige Aufgaben, numerische Antwort prüfen oder Lösung ansehen.

## Modell

Ideale, ursprünglich ungeladene Kondensatoren im elektrostatischen Gleichgewicht. In Reihe sind die Ladungsbeträge gleich, parallel sind die Spannungen gleich. Die Gesamtladung bezeichnet den Ladungsbetrag am Anschluss der Ersatzkapazität, nicht die Summe der Ladungsbeträge aller Bauteile. Keine Aufladezeit, keine parasitären Kapazitäten. Vergleich zu Widerständen über die umgekehrten Ersatzregeln.

## Start und Prüfung

Python 3 mit tkinter, matplotlib, numpy und Pillow. Start: `python kondensatorschaltungen.py`. Automatisierte Prüfung: `python kondensatorschaltungen.py --test`.

5 Testgruppen bestanden (darunter 400 zufällig erzeugte Modellfälle, Ladungserhaltung, Energiebilanz, Grenzfall U = 0, Grafikrendering). Python-Darstellung nach Nutzerfeedback überarbeitet und für HTML freigegeben. 400 numerische Python/HTML-Vergleichsfälle, 8 Eingabetests und simulierte DOM-Bedienprüfung bestanden. Tatsächlicher Browser-Praxistest steht noch aus.
