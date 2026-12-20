# 14 – Millikan-Versuch

Kursstufe, Skriptkapitel 1.15 / 1.17.

[Python-Datei herunterladen](https://raw.githubusercontent.com/KN-RBG/Physik_Elektrisches_Feld/main/simulationen/14_millikan/millikan.py)

[HTML-Simulation starten](https://kn-rbg.github.io/Physik_Elektrisches_Feld/simulationen/14_millikan/simulation.html)

[QR-Code (SVG)](https://kn-rbg.github.io/Physik_Simulationen/assets/qr/millikan.svg)

## Untersuchungen

- Modellmodus: Radius, vorzeichenbehaftete ganzzahlige Ladungszahl, Plattenabstand und Spannung variieren, Feld ein- und ausschalten; Kräfte und Bewegung beobachten.
- Messmodus: unbekannte geladene Tröpfchen, zunächst Sinkgeschwindigkeit bei abgeschaltetem Feld übernehmen, Radius bestimmen, Schwebespannung einstellen und Ladung bestimmen. Modellwerte optional anzeigen.
- Orts- und Geschwindigkeitsdiagramm, beschleunigbare Simulationszeit, Start/Pause und Position zurücksetzen.
- Gemessene Ladungen zur Messreihe hinzufügen; Ladungsbeträge gegen Messungsnummer und optionales Raster von Vielfachen der Elementarladung.
- Gesonderte Auswerteformeln, Schieberegler und direkte Eingaben, Dezimalkomma.

## Modell

Ideale Luftplatten; Öl-Dichte 900 kg/m³, Luft-Dichte 1,2 kg/m³, dynamische Viskosität 1,81·10⁻⁵ Pa·s. Stokes-Reibung, Gewicht, Auftrieb und elektrische Kraft; exakte Zeitlösung der linearen Bewegungsgleichung. Aufwärts positiv, U ist Potenzial der oberen minus unteren Platte. Sinkmesswert ist der berechnete Stokes-Endwert, nicht eine verrauschte manuelle Zeitmessung. Schwebezustand innerhalb von 1 % der effektiven Gewichtskraft erkannt; Ladungswert daraus näherungsweise. Keine Brown'sche Bewegung, keine Cunningham-Korrektur, keine realistische Laboroberfläche. Tröpfchen stark vergrößert dargestellt.

## Start und Prüfung

Python 3 mit tkinter, numpy, matplotlib, Pillow. Start: `python millikan.py`. Selbsttest: `python millikan.py --test`.

6 Testgruppen bestanden (darunter 400 zufällige Modellfälle mit Rückrechnung von Radius und Ladung, Kräftevorzeichen, Bewegungsintegration, Neutralfall, Eingaben und Grafikrendering). Python-Version für HTML freigegeben. 400 numerische Python/HTML-Vergleichsfälle, 8 Eingabetests, Plattenkontakt und simulierte DOM-Bedienprüfung bestanden. Browser-Praxistest steht aus.
