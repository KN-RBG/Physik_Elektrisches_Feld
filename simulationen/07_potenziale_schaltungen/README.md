# 07 – Potenziale und Spannungen in Schaltungen

Kursstufe, Skript 1.10 (S. 1-55–1-61).

**[HTML-Simulation direkt öffnen](https://kn-rbg.github.io/Physik_Elektrisches_Feld/simulationen/07_potenziale_schaltungen/simulation.html)**

[Python-Datei herunterladen](https://raw.githubusercontent.com/KN-RBG/Physik_Elektrisches_Feld/main/simulationen/07_potenziale_schaltungen/potenziale_schaltungen.py)

## Bedienung

- Fünf Schaltungen: drei Spannungsquellen in Reihe, Reihenwiderstände mit Schalter, zwei parallele Zweige mit eigenen Schaltern, unbelastetes Potentiometer und zwei trennbare Schaltungsteile.
- Quellenspannungen, Polung, Widerstände, Abgriff und Schalter einstellen. Regler besitzen synchronisierte Zahlenfelder; Komma und Punkt zulässig.
- Masse, blauen Multimeter-Anschluss A (COM) und roten Anschluss B (V) per Knotenauswahl oder Klick auf das Schaltbild setzen. Die beiden Messleitungen A/B vertauschen. Der Bezugspunkt hat per Definition φ = 0 V.
- Multimeteranzeige im Gleichspannungsbereich: U_AB = φ(B) − φ(A). Die Messrichtung A → B ist fest definiert.
- Potenzialdiagramm mit freiem Start- und Endknoten, Auswahl aller einfachen Knotenwege, Umkehrung und vollständigen Umläufen (gleicher Start- und Endknoten). COM → V übernimmt die Multimeter-Messpunkte. Der gewählte Weg kann violett markiert werden; Δφ = φ(Ende) − φ(Start). Gestrichelte Verbindung: offener Schalter, kein durchgehend leitender Weg. Knotenfolge, keine räumliche Interpolation.
- Übungsmodus: Messwerte und Diagramm ausblenden, Spannung berechnen und überprüfen; auch „nicht bestimmt“ ist als Antwort möglich.

## Modellgrenzen

Ideale Quellen, Leitungen, Schalter und unbelastetes Voltmeter; lineare ohmsche Widerstände. Keine realen Lampenkennlinien. Der Solver berechnet Spannungen und Ströme mittels modifizierter Knotenanalyse. Frei schwebende Komponenten haben keine definierten Potenziale zur gewählten Masse. Differenzen innerhalb derselben Komponente sind dagegen bestimmt.

## Python

Python 3 mit NumPy, Matplotlib und Tkinter (Pillow als Matplotlib-Abhängigkeit). Größen und Indizes werden mit MathText dargestellt, ohne externe LaTeX-Installation. Start: `python potenziale_schaltungen.py`. Tests: `python potenziale_schaltungen.py --test`.

## HTML

[HTML-Simulation öffnen](https://kn-rbg.github.io/Physik_Elektrisches_Feld/simulationen/07_potenziale_schaltungen/simulation.html)

Stand: Python und HTML implementiert; 22 Python- und 17 HTML-Modell-/Eingabetests, simulierte DOM-Bedienprüfung und 200 numerische Python/HTML-Vergleichsfälle bestanden. HTML vom Nutzer am 19.12.2026 nach Korrektur des direkten Links freigegeben. Zentrales Portal einschließlich QR-Code aktualisiert.
