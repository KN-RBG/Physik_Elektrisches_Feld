# 08 – Plattenkondensator – Ladung, Feldstärke und Kapazität

Kursstufe, Skript 1.11–1.12, S. 1-62–1-68.

[HTML-Simulation starten](https://kn-rbg.github.io/Physik_Elektrisches_Feld/simulationen/08_flaechenladungsdichte/simulation.html)

[Python-Datei herunterladen](https://raw.githubusercontent.com/KN-RBG/Physik_Elektrisches_Feld/main/simulationen/08_flaechenladungsdichte/flaechenladungsdichte.py)

## Untersuchungen

1. Ladungsentnahme per idealisiertem Ladungslöffel mit variabler Teilfläche, Position und Plattenvorzeichen.
2. Ladung einer Platte als Funktion ihrer Fläche bei konstanter Spannung und konstantem Abstand.
3. Ladung als Funktion der Spannung bei konstanter Fläche und konstantem Abstand.
4. Ladung als Funktion des Plattenabstands bei konstanter Fläche und Spannung.
5. Linearisierung der Abstandsabhängigkeit gegen 1/d.
6. Flächenladungsdichte als Funktion der Feldstärke; optionaler Quotient in SI-Einheiten zur Bestimmung der elektrischen Feldkonstante.
7. Kapazität: ein bis drei Plattenkondensatoren mit unabhängig veränderbarer Fläche und Abstand bei gemeinsamer Spannung; Q-U-Diagramm mit C als Steigung und zuschaltbarem Steigungsdreieck für Kondensator 1. Auch bei U = 0 bleibt C definiert.

Alle Parameterregler mit synchronisierten Zahleneingaben (Komma oder Punkt). Die Kurve hält die jeweils übrigen Parameter konstant; diese können bewusst neu eingestellt werden. Position des Ladungslöffels auch direkt im Plattenbild wählbar. Grafiken schematisch; Ladungszeichen und Feldlinienzahl qualitativ. Quotient bzw. Produkt zuschaltbar. Kein Messdatenexport.

Modell: angeschlossene ideale Spannungsquelle, homogenes Feld, Randfelder vernachlässigt, Luft als Vakuum angenähert. Ladungsentnahme rückwirkungsfrei auf unverändertem Ausgangszustand; keine realistische Laboroberfläche. Q und σ sind Beträge einer Platte, Q₀ vorzeichenbehaftet. Bei E = 0 ist σ/E nicht definiert. Die idealen Zusammenhänge liegen der Simulation zugrunde; die Ziffernausgabe stellt keine experimentelle Messgenauigkeit dar.

Python 3 mit NumPy, Matplotlib (inklusive Pillow) und Tkinter. Start: `python flaechenladungsdichte.py`. Tests: `python flaechenladungsdichte.py --test`.

Stand: Python und HTML verfügbar. 14 Python-Tests, 12 bisherige HTML-Modelltests, zusätzliche Tests zum Kapazitätsvergleich, simulierte HTML-Bedienprüfung, 160 Python/HTML-Vergleichsfälle mit je sechs bisherigen Diagrammen sowie 160 zusätzliche Vergleichsfälle im Kapazitätsmodus bestanden. Praktische Tests im Desktop- bzw. Webbrowser stehen noch aus.
