# 13 – Kondensatorkraft und Kirchhoffsche Spannungswaage

Kursstufe, Skriptkapitel 1.14 / 1.17.

[Python-Datei herunterladen](https://raw.githubusercontent.com/KN-RBG/Physik_Elektrisches_Feld/main/simulationen/13_kondensatorkraft_spannungswaage/kondensatorkraft_spannungswaage.py)

## Untersuchungen

- Kraftgesetz für ideale Luftplatten: Plattenfläche, Abstand und Spannung variieren. Elektrische Kräfte und Feldrichtung, Messwerte, Herleitung mit E/2, fünf Kraftdiagramme (gegen U, U², d, 1/d² und A).
- Tarierte Kirchhoffsche Nullwaage: Hebelarme, Gegengewicht (Messbereich und Feinjustierung in 0,1 mg bzw. 1 mg), bekannte oder unbekannte Spannung. Bei unbekannter Spannung liefert die Richtung des Drehmomentüberschusses die Abgleichinformation. Nach Nullstellung wird die Spannung aus der eingestellten Masse zurückgerechnet. Optional tatsächliche Spannung aufdecken.
- Synchronisierte numerische Eingabefelder und Regler, Dezimalkomma.

## Modell

Ideale parallele Luftplatten, keine Randfelder und keine Durchschlagsgrenzen, tarierte Waage im Momentengleichgewicht. Die Zeichnung bleibt in der Nullstellung; sie zeigt keine zeitliche Bewegung. Nulltoleranz ±0,05 mg bezogen auf die Gleichgewichtsmasse; g = 9,81 m/s². Der obere Kondensatorbelag ist an der Waage befestigt; die anziehende elektrische Kraft und die zusätzliche Gewichtskraft wirken auf gegenüberliegenden Seiten. Keine reale Laboroberfläche oder Anleitung zum Betrieb mit Hochspannung.

## Start und Prüfung

Python 3 mit tkinter, numpy, matplotlib, Pillow. Start: `python kondensatorkraft_spannungswaage.py`. Selbsttest: `python kondensatorkraft_spannungswaage.py --test`.

6 Testgruppen bestanden (darunter 400 zufällige Modellfälle mit Rückrechnung und Gleichgewicht, Skalengesetze, Eingaben, Nullstellung und Grafikrendering). Interaktiver Desktop-Praxistest und HTML-Version stehen noch aus.
