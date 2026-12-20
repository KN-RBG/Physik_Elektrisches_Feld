# 17 – Laden und Entladen eines Kondensators

[HTML starten](https://kn-rbg.github.io/Physik_Elektrisches_Feld/simulationen/17_kondensator_rc/simulation.html) · [Python-Datei herunterladen](https://raw.githubusercontent.com/KN-RBG/Physik_Elektrisches_Feld/main/simulationen/17_kondensator_rc/kondensator_rc.py)

## Untersuchung

- Idealer RC-Kreis: Laden mit konstanter Quellenspannung aus ungeladenem Zustand; Entladen aus vollständig geladenem Zustand bei abgetrennter Quelle.
- Spannung, Widerstand und Kapazität per Schieberegler bzw. direkter Eingabe veränderbar. Zeitmarke in Diagrammen verschiebbar; Animation mit wählbarem Zeitraffer (1×: eine Zeitkonstante pro realer Sekunde), Pause und Reset.
- Drei Auswertungen: Zeitverläufe von U_C, I und Q; grafische und rechnerische Kapazitätsbestimmung über Halbwertszeit bzw. Zeitkonstante (theoretische Lösung ein-/ausblendbar); Leistung und Energie in Kondensator, Widerstand und Quelle.
- Stromreferenz positiv im Uhrzeigersinn (beim Laden zur oberen Platte); negativer Strom beim Entladen. Widerstandsleistung stets positiv. Die Fläche unter P_R(t) bis zur Zeitmarke entspricht W_R.
- Ideale Bauteile; keine Messdatenabweichung. Die Zeitachse reicht jeweils bis 6τ und passt sich an R und C an. Beim Ändern von R oder C bleibt t/τ konstant. Moduswechsel beginnt beim jeweiligen Anfangszustand mit t=0.

## Start

Python 3 mit tkinter, numpy, matplotlib und Pillow. Start mit `python kondensator_rc.py`, Selbsttest mit `python kondensator_rc.py --test`.

8 automatisierte Testgruppen einschließlich 400 zufälliger Parameterfälle jeweils für Laden und Entladen, Energie- und Leistungsbilanz, Ableitung, Integral, Grenzwerte und Grafikrendering bestanden. HTML-Version mit 800 Python/JavaScript-Vergleichsfällen (400 Parametersätze für Laden und Entladen), Zeitverfahren, simulierter DOM-Bedienprüfung einschließlich Animation und Grafik-Grenzfällen getestet. Echter Browser-Praxistest offen.
