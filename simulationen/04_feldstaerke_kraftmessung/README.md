# 04 – Elektrische Feldstärke und Kraftmessung

Kapitel 1.8 des Unterrichtsskripts, Kursstufe.

## HTML

[Browser-Simulation starten](https://kn-rbg.github.io/Physik_Elektrisches_Feld/simulationen/04_feldstaerke_kraftmessung/). Eigenständige HTML-Datei ohne externe Bibliotheken.

## Python

[Python-Datei herunterladen](feldstaerke_kraft.py). Benötigt Python 3, NumPy, Matplotlib und Tkinter. Start: `python feldstaerke_kraft.py`.

- Ladung, Masse, Fadenlänge und vorzeichenbehaftete Feldstärke ändern; synchronisierte Schieberegler und direkte Eingabefelder (Komma oder Punkt).
- Homogenes Feld und Randfeld umschalten; im Randfeld die Feldquelle vertikal verschieben.
- Feldvektoren, Kräfte an der Kugel, Kräfteparallelogramm und Kleinwinkelnäherung zuschalten.
- Diagramme der horizontalen elektrischen Kraft und horizontalen Auslenkung in Abhängigkeit von der Ladung; aktuelles Wertepaar markiert.

## Physik

Statisches Kräftegleichgewicht einer geladenen Pendelkugel. Vektoriell gilt F_el = q E und F_G + F_el + F_S = 0. Für ein horizontales homogenes Feld gilt F_el,x = mg tan(α), s = l sin(α), bei kleinen Winkeln s ≈ l q E/(mg). Für q = 0 lässt sich E nicht über F/q bestimmen.

Im Randfeld wird die lokale Feldstärke am Ort der ausgelenkten Kugel berechnet, einschließlich der vertikalen Komponente. E₀ ist die vorzeichenbehaftete horizontale Feldstärke im Zentrum der Plattenanordnung. Bei vertikaler Feldkomponente ist mg tan(α) im Allgemeinen nicht gleich F_el,x.

Modellgrenzen: Punktladungsnäherung für die Kugel; keine Rückwirkung auf die Quelle, keine Pendeldynamik. Randfeld zweier gleichmäßig geladener, endlich hoher, unendlich tiefer Streifen (2D-Näherung); keine exakte Lösung für endliche leitende Äquipotenzialplatten. Fadenlänge 4–12 cm, um im gewählten Parameterbereich störende Mehrdeutigkeiten der Gleichgewichtslagen zu vermeiden. Die Eindeutigkeit wurde stichprobenartig im Parameterraum getestet.

## Status

Python implementiert; elf automatisierte Modell- und Eingabetests bestanden (`python feldstaerke_kraft.py --test`), statische Darstellungen geprüft. HTML implementiert; elf Modell-/Eingabetests sowie simulierte DOM-Bedienprüfungen bestanden; 80 numerische Python/HTML-Vergleichsfälle mit einer maximalen Abweichung unter 10⁻⁹. Browser-Praxistest des veröffentlichten Stands offen. Kein CSV-Export gemäß Projektstandard.
