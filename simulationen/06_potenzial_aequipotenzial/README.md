# 06 – Potenzial, Äquipotenziallinien und Potenzialsonden

Kapitel 1.10, Skriptseiten 1-52–1-54 (Kursstufe).
[Python-Datei herunterladen](potenzial_aequipotenzial.py). Benötigt Python 3, NumPy, Matplotlib und Tkinter. Start: `python potenzial_aequipotenzial.py`.

## HTML

[Browser-Simulation starten](https://kn-rbg.github.io/Physik_Elektrisches_Feld/simulationen/06_potenzial_aequipotenzial/). Eigenständige HTML-Datei ohne externe Bibliotheken; Bezugspunkt und Sonden mit Maus oder Touch verschiebbar. 3D-Potenziallandschaft mit frei einstellbarer Drehung und Neigung; Äquipotenziallinien numerisch aus dem Potentialgitter berechnet.

## Betriebsarten

- Plattenkondensator / idealisierte Flammensonde: negative Platte links, positive Platte rechts, Plattenabstand 20 cm; U₀ veränderbar. Ohne Flamme wird im Feldinneren kein verlässlicher Sondenmesswert angenommen; bei Kontakt mit den Platten wird das Plattenpotenzial gemessen. Die Diagramme zeigen weiterhin das theoretische Potenzial.
- Wasserwanne: idealisierte lineare Potenzialverteilung, U₀ in Volt; keine Elektroden- und Randeffekte.
- Punktladungen im Vakuum: Einzelpunktladung, Dipol, gleichnamige Ladungen, drei Punktladungen; Ladungswerte einstellbar. Feste Quellpositionen je Anordnung, additive Coulomb-Potenziale und Feldvektoren.

## Bedienung

Bezugspunkt R, Sonde B und optional zweite Sonde A über synchronisierte Zahlenfelder, Schieberegler oder Maus im Feldbild verschieben. Potenzialfarben, beschriftete Äquipotenziallinien und Feldvektoren zuschaltbar. Potenzialprofile entlang x auf Höhe der Sonden, Balkendiagramm der Potenziale mit Differenzpfeil; optional 3D-Potenziallandschaft statt Balkendiagramm.

## Physik und Grenzen

Potenzial relativ zu R: φ(P) = φ_raw(P) − φ_raw(R). Messrichtung R → B bzw. A → B, U_RB = φ_B − φ_R bzw. U_AB = φ_B − φ_A. Änderung des Bezugspunkts verschiebt die Einzelpotenziale, aber nicht die Differenz zwischen A und B. Das Feld zeigt in Richtung fallenden Potenzials; bei Bewegung auf Äquipotenziallinien ändert sich φ nicht.

Homogene Felder (keine Randfelder); die Flammensonde ist nur ein didaktisches Messmodell, kein Modell der Ladungstransportprozesse in der Flamme. Bei Punktladungen wird ein Abstand unter 0,85 cm von aktiven Ladungen zur Visualisierung und Sondierung ausgeblendet. Potenzialfarben und Darstellungshöhe der 3D-Punktladungslandschaft sind zur Übersicht begrenzt, Messwerte außerhalb des Nahbereichs nicht. Feldpfeile sind für die Übersicht skaliert.

## Status

Python implementiert; 14 automatisierte Modell-, Eingabe-, simulierte Mausbedienungs- und Rendertests bestanden (`python potenzial_aequipotenzial.py --test`), statische Darstellungen geprüft. HTML implementiert; 16 automatisierte Modell-/Eingabetests sowie simulierte DOM-Bedienprüfungen bestanden; 120 numerische Python/HTML-Vergleichsfälle mit einer maximalen Abweichung unter 10⁻⁷. Browser-Praxistest des veröffentlichten Stands offen. Kein CSV-Export.
