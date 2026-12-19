# 02 – Stromstärke und Ladung

Python 3, NumPy, Matplotlib, Tkinter. Start: `python stromstaerke_ladung.py`; Modelltests: `python stromstaerke_ladung.py --test`.

- Vier Stromverläufe: konstant, Rechteckimpulse, sinusförmig, frei veränderbare Stützpunkte (mit Maus ziehen).
- Vorzeichenbehaftete Stromstärke und Ladung Q(t), Anfangsladung, Zeitintervall und Messzeitpunkt.
- Exakte Integrale je Modell, positive/negative Integralflächen, mittlere Stromstärke, Sekante und Tangente mit zuschaltbaren Steigungsdreiecken und Formeln. Am Stromsprung ist die Tangente nicht definiert.
- Keine Messwertspeicherung oder CSV-Ausgabe.
- Zwölf Python-Modell- und Eingabetests bestanden; statische Diagramme grafisch geprüft. Interaktiver GUI-Praxistest steht aus. HTML erstellt; elf HTML-Modelltests und acht Eingabe-/Synchronisationstests bestanden. HTML-Praxistest steht aus.

[HTML-Simulation starten](https://kn-rbg.github.io/Physik_Elektrisches_Feld/simulationen/02_stromstaerke_ladung/). Eigenständig ohne externe Bibliotheken.

Alle Parameterregler besitzen ein synchronisiertes Eingabefeld (Dezimalkomma oder Dezimalpunkt; Enter oder Verlassen des Feldes übernimmt den Wert). Auflösung: 0,01 für Strom, Zeit und Ladung; 1 Prozentpunkt beim Tastgrad. Bestehende Wertebereiche bleiben unverändert.
