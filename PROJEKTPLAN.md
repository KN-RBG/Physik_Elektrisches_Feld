# Projektplan – Elektrisches Feld (Kursstufe)

Stand: 20.12.2026. Abgestimmt auf das vorliegende Unterrichtsskript, Kapitel 1 (Kursstufe, 5-stündiger Kurs). Seitenangaben bezeichnen die gedruckte Skriptpaginierung 1-…; das PDF selbst wird nicht veröffentlicht.

## Physikalische Simulationen in Unterrichtsreihenfolge

17 skriptbezogene eigenständige Simulationen (09 in 08 integriert), davon 01 als vorhandene Ausgangsversion. Alle 17 sind in Python und HTML implementiert; drei zusätzliche Vertiefungen (19–21) sind auf Nutzerwunsch vorerst zurückgestellt. Die Nummer 01 und ihr Pfad bleiben unverändert, auch wenn sie in der Unterrichtsfolge nach 02 steht. Die Ladungsmessung mit dem Fadenpendel (Kapitel 1.3) entfällt. Die Nummerierung 01–18 bleibt bestehen; 09 entfällt als eigenständige Simulation und wird in 08 integriert. Die Nummern 19–21 bleiben für die zurückgestellten Vertiefungen reserviert.

| Nr. | Skriptkapitel | Skriptseiten | Simulation | Schwerpunkt / geplante Funktion | Status |
|---|---|---|---|---|---|
| 02 | 1.2 | 1-30–1-31 | Stromstärke und Ladung | Konstante, pulsierende und frei veränderliche Ströme; I(t), Q(t); vorzeichenbehaftete Fläche unter I(t), mittlere und momentane Stromstärke, Tangente an Q(t). | Python und HTML implementiert; je 11 Modelltests bestanden; HTML-Praxistest offen |
| 01 | 1.4–1.6 | 1-34–1-39 | Elektrische Feldlinien | Vorhandene Version als Grundlage. Einzelne Punktladungen, gleich- und ungleichnamige Ladungen, verschiedene Beträge, Plattenkondensator, Punktladung und leitende Platte; Richtung und Dichte; Sondierung mit Kraftvektor; Feldlinien sind keine allgemeinen Teilchenbahnen. | Python und HTML vom Nutzer freigegeben; Browserprüfung erfolgreich (Cache-Problem behoben) |
| 03 | 1.7 | 1-40 | Leiter, Influenz und elektrische Abschirmung | Isolierter Hohlraumleiter ohne Innenladung, Umverteilung von Oberflächenladungen, Feldüberlagerung und feldfreie Hohlräume im elektrostatischen Gleichgewicht; Modellvergleich mit stromdurchflossenem ohmschem Leiter (Feld im Inneren). | Python und HTML implementiert; 11 HTML-Modelltests, Eingabe- und Oberflächenprüfungen bestanden; HTML-Praxistest offen |
| 04 | 1.8 | 1-41–1-44 | Elektrische Feldstärke und Kraftmessung | Ausgelenktes geladenes Pendel im Kondensator, verschiebbare Feldquelle, Randfeld, Kräfteparallelogramm, F_el = qE, exakte sowie Kleinwinkelnäherung; F(q)- und s(q)-Diagramme. | Python und HTML implementiert; je elf Modell-/Eingabetests sowie 80 numerische Python/HTML-Vergleichsfälle bestanden; HTML-Praxistest offen |
| 05 | 1.9 | 1-45–1-51 | Elektrische Spannung und Überführungsarbeit | U = ΔW/q; Arbeit entlang unterschiedlicher Wege zwischen zwei Punkten im elektrostatischen Feld (auch frei definierbarer Weg mit interaktiv bearbeitbaren Wegpunkten), Vorzeichen bei ±q, U = Ed im homogenen Feld; Auseinanderziehen geladener Platten bei Q konstant gegenüber U konstant; optional Gewitter-Kontext als Anwendungsaufgabe. | Python und HTML implementiert; je 15 automatisierte Tests, simulierte DOM-Bedienprüfungen und 100 numerische Python/HTML-Vergleichsfälle bestanden; HTML-Praxistest offen |
| 06 | 1.10 | 1-52–1-54 | Potenzial, Äquipotenziallinien und Potenzialsonden | Idealisierte Flammensonde und Wasserwannen-Analogie; eine Sonde mit frei wählbarem Bezugspunkt oder zwei unabhängig bewegliche Sonden; φ(x)-Diagramm, Äquipotenziallinien, U_AB = φ_B − φ_A mit eindeutig definierter Messrichtung. | Python und HTML implementiert, einschließlich Punktladungen und 3D-Potenziallandschaft; 14 Python- und 16 HTML-Modell-/Eingabetests, simulierte Bedienprüfungen sowie 120 numerische Python/HTML-Vergleichsfälle bestanden; HTML-Praxistest offen |
| 07 | 1.10 | 1-55–1-61 | Potenziale und Spannungen in Schaltungen | Ideale Spannungsquellen in Reihe mit umkehrbarer Polung, Massepunkt, Schalter und frei wählbare Messpunkte; Potenzialverlauf mit freier Wegwahl, Alternativwegen und Umläufen, Multimeter, Übungsmodus; Potenziale frei schwebender Knoten nicht willkürlich festlegen. | Python und HTML implementiert (fünf Schaltungen, 22 Python- und 17 HTML-Tests, simulierte DOM-Bedienprüfung und 200 Python/HTML-Vergleichsfälle bestanden); HTML vom Nutzer freigegeben |
| 08 | 1.11–1.12 | 1-62–1-68 | Plattenkondensator – Ladung, Feldstärke und Kapazität | Ladungslöffel als Modell, Q(A), Q(U), Q(d), Q(1/d); jeweils andere Parameter konstant halten; σ = Q/A, σ = ε₀E (Vakuum/Luft-Näherung), Bestimmung von ε₀ anhand angezeigter Größen; Kapazitätsvergleich bis zu drei Plattenkondensatoren, Q-U-Diagramm mit C als Steigung, Steigungsdreieck. | Python und HTML implementiert (sieben Untersuchungen, 14 Python-Tests, zusätzliche HTML-Kapazitätstests, simulierte Bedienprüfung, je 160 Python/HTML-Vergleichsfälle für die ursprünglichen Diagramme und den Kapazitätsvergleich); Praxistests offen |
| 09 | 1.12 | 1-68 | Kapazität eines Plattenkondensators | In Simulation 08 integriert; keine separate Simulation. | Entfällt |
| 10 | 1.12 | 1-69–1-73 | Dielektrikum und Polarisation | Einfügen/Entfernen eines idealen Dielektrikums parallel oder senkrecht zu den Platten (Einfüllfaktor 0–100 %, Teilflächen bzw. Teildicken, Parallel- bzw. Reihenschaltung); Polarisation und Gegenfeld, εᵣ, C, Q, E, U, Diagramme gegen Einfüllfaktor oder εᵣ; Vergleich angeschlossene Spannungsquelle (U konstant) und isolierter Kondensator (Q konstant). | Python und HTML implementiert (15 Python-Tests, 12 HTML-Modelltests, simulierte Bedienprüfung und 240 Python/HTML-Vergleichsfälle mit beiden Diagrammachsen bestanden); Praxistests offen |
| 11 | 1.13 | 1-74–1-84 | Reihen- und Parallelschaltung von Kondensatoren | Verschiedene C, Ladungstrennung, Teilspannungen, Gesamtladung und Ersatzkapazität; Vergleich mit Widerständen, gemischte Schaltungen und Übungsmodus; idealisierte anfangs ungeladene Kondensatoren. | Python und HTML implementiert; Python-Darstellung nach Nutzerfeedback überarbeitet; 5 Python-Testgruppen, 400 Python/HTML-Vergleichsfälle, 8 Eingabetests und simulierte DOM-Bedienprüfung bestanden; HTML-Praxistest offen |
| 12 | 1.14 | 1-85–1-87 | Energie im Kondensatorfeld | W = ½CU², Fläche unter U(Q), Energiedichte; Energie bei Geometrie- und Materialänderung für U bzw. Q konstant; Energieaustausch mit Quelle und mechanische Arbeit unterscheiden. | Python und HTML implementiert; 8 Python-Testgruppen, 400 Python/HTML-Vergleichsfälle, 20 Parametersperr- und 8 Eingabetests sowie simulierte DOM-Bedienprüfung bestanden; HTML-Praxistest offen |
| 13 | 1.14 / 1.17 | 1-87; 1-115–1-117 | Kondensatorkraft und Kirchhoffsche Spannungswaage | Idealisiertes Kräftegleichgewicht einer Balkenwaage; F = ½ε₀A(U/d)² bei ideal parallelen Luftplatten; Abhängigkeit von U² und d, Rückrechnung der Spannung; keine realistische Laboroberfläche. | Python und HTML implementiert; 6 Python-Testgruppen, 400 Python/HTML-Vergleichsfälle, 8 Eingabetests und simulierte DOM-Bedienprüfung bestanden; HTML-Praxistest offen |
| 14 | 1.15 / 1.17 | 1-88; 1-105–1-110 | Millikan-Versuch | Öltröpfchen, Gewicht, Auftrieb, Stokes-Reibung und elektrische Kraft; Sinkgeschwindigkeit und Schwebezustand, Tröpfchenradius, Ladungsbestimmung, Quantelung; Histogramm mehrerer Tröpfchen als mögliche spätere Erweiterung. | Python und HTML implementiert; 6 Python-Testgruppen, 400 Python/HTML-Vergleichsfälle, 8 Eingabetests, Plattenkontakt und simulierte DOM-Bedienprüfung bestanden; Messreihe integriert; HTML-Praxistest offen |
| 15 | 1.16 / 1.17 | 1-89–1-91; 1-111–1-112 | Radiales Coulomb-Feld und Coulomb-Kraft | Geladene Kugel außerhalb als Punktladung (idealisiert), verschiebbare E-Sonde, E(r), E(Q), E(1/r²), Kraft zwischen zwei Ladungen, Vektorvorzeichen, Einfluss des Kugelradius bei konstantem Q; Diagramme zur Prüfung des Abstandsgesetzes. | Python und HTML implementiert; 7 Python-Testgruppen, 400 Python/HTML-Vergleichsfälle, alle 8 Diagramme und simulierte DOM-Bedienprüfung bestanden; HTML-Praxistest offen |
| 16 | 1.6 / 1.8 / 1.16 | 1-38–1-43; 1-89–1-90 | Überlagerung elektrischer Felder | Vertiefung nach Coulomb: mehrere Punktladungen, verschiebbare Messsonde, maßstäbliche Einzelvektoren, Pfeilkette und Parallelogramm, resultierendes E, Neutralpunkte und optionaler Übungsmodus. Kein zweiter Feldlinieneditor. | Python und HTML implementiert; 9 Python-Testgruppen, 400 Python/HTML-Vektorvergleichsfälle, 105 Neutralpunkt-Konfigurationen und simulierte DOM-Bedienprüfung bestanden; HTML-Praxistest offen |
| 17 | 1.17 | 1-100–1-104 | Laden und Entladen eines Kondensators | RC-Schaltung, U_C(t), I(t), Q(t), Halbwertszeit und Zeitkonstante τ = RC; grafische und rechnerische C-Bestimmung, P(t) und Energieintegral; Vorzeichen des Stroms und Energie im Widerstand beachten. | Python und HTML implementiert; 8 Python-Testgruppen, 800 Python/HTML-Vergleichsfälle (400 Parametersätze für beide Vorgänge), beide Zeitverfahren, simulierte Bedienprüfung einschließlich Animation und Grafik-Grenzfälle bestanden; HTML-Praxistest offen |
| 18 | 1.17 | 1-118 | Kapazitätsbestimmung bei linearer Spannungsänderung | Idealisierte lineare Spannungsrampe, I = C·dU/dt, C = IΔt/ΔU; Messungen mit einzelnen Kondensatoren sowie Reihen-/Parallelschaltung; Anzeige der relevanten physikalischen Größen. | Python und HTML implementiert; 7 Python-Testgruppen, 2400 Python/HTML-Vergleichsfälle, simulierte Bedienprüfung der Zeitmarken und Grafik-Grenzfälle bestanden; HTML-Praxistest offen |


## Zurückgestellte Vertiefungssimulationen (über das Skript hinaus)

Vorerst nicht umzusetzen; bei Bedarf später wieder aufnehmen.

| Nr. | Bezug zum Skript | Simulation | Schwerpunkt / geplante Funktion | Status |
|---|---|---|---|---|
| 19 | 1.8 / 1.12 / 1.16 | Elektrischer Dipol im elektrischen Feld | Zwei entgegengesetzte Ladungen mit festem Abstand, Dipolmoment p, Drehmoment τ = p × E, Orientierung und potenzielle Energie im homogenen Feld; Einzelkräfte und resultierende Kraft im inhomogenen Feld (endlicher Dipol), Bezug zur Polarisation. | Zurückgestellt |
| 20 | 1.7 / 1.10 | Ladungsausgleich zwischen leitenden Kugeln | Zwei Kugeln mit variablen Radien und Anfangsladungen, elektrische Verbindung und Trennung, Ladungserhaltung und gemeinsames Potenzial im Gleichgewicht; quantitative Näherung bei weit voneinander entfernten Kugeln, schematischer Ladungstransport. | Zurückgestellt |
| 21 | 1.5 / 1.7 / 1.11 | Spitzenwirkung und Ladungsverteilung auf Leitern | Verschiedene glatte Leitergeometrien, leitende Äquipotenzialoberfläche, lokale Oberflächenladungsdichte und Feldstärke; Einfluss des Krümmungsradius und qualitative Anwendung Blitzschutz; idealisierte Geometrien und Modellgrenzen kennzeichnen. | Zurückgestellt |

## Zusätzliche Funktionen innerhalb der vorhandenen Simulationen

Die folgenden Punkte werden als fachliche Erweiterungen der passenden Simulationen berücksichtigt, ohne neue redundante Programme anzulegen. Sie können bei Bedarf auch nach der ersten Freigabe ergänzt werden.

- 01 Elektrische Feldlinien: freie Anordnung mehrerer Punktladungen und vorbereitete Versuchsanordnungen.
- 03 Leiter und Abschirmung: geerdete und isolierte Leiter, Hohlraum mit eingeschlossener Ladung.
- 06 Potenzial: zusätzlich Punktladungen, Dipole und Ladungskombinationen; optionale dreidimensionale Potenziallandschaft.
- 08 Kapazität: optional Kugel-, Zylinder- und Drehkondensator.
- 10 Dielektrikum: seitliche Teilfüllung und Teilfüllung in Feldrichtung integriert, lokale Feldstärken für Reihenschichtung.
- 12 Kondensatorenergie: Kraft auf teilweise eingeschobenes Dielektrikum unter konsistenter Berücksichtigung der Randbedingungen und der Energiebilanz.
- 15 Coulomb-Feld: Vergleich mit dem Gravitationsfeld.
- 16 Superposition: freier Experimentierbaukasten für beliebig angeordnete Punktladungen, quantitative Vektorauswertung statt eines zweiten Feldlinieneditors.

## Optionale spätere Simulationen (nicht Teil der 20)

- Technische Anwendungen elektrostatischer Felder: Lackieren, Elektrofilter, Laserdrucker/Kopierer und elektrostatische Stofftrennung als idealisierte Modellansichten.
- Bandgenerator und Influenzmaschine: Ladungstrennung, Ladungstransport, Aufbau einer Potenzialdifferenz und Energieumwandlung.


## Zuordnung zum Praktikum (1.17)

- Lade-/Entladekurven und Kapazitätsbestimmung mit Halbwertszeit: 17.
- Millikan: 14.
- Coulomb-Gesetz: 15.
- Spezifische Elektronenladung e/m: vorhandenes [Fadenstrahlrohr](https://kn-rbg.github.io/Physik_Magnetfeld/simulationen/12_fadenstrahlrohr/).
- Kirchhoffsche Spannungswaage: 13.
- Kapazität über lineare Spannungsrampe: 18.

## Entwicklungsumfang und spätere Auswertungsfunktionen

- Zuerst schlanke physikalische Modell-Simulationen mit interaktiven Einstellungen, direkter Anzeige relevanter Größen, anschaulichen Diagrammen und Sonden, wenn fachlich sinnvoll.
- Keine allgemeine Verpflichtung zu Messwertspeicherung, Messreihen, CSV-Export, Messrauschen, statistischer Auswertung oder Ausgleichsrechnungen. Solche Funktionen werden bei konkretem Unterrichtsbedarf nachträglich ergänzt und bei der Entwicklung nicht vorweggenommen.
- Modellberechnung möglichst von Oberfläche und Auswertung trennen, damit spätere Erweiterungen unkompliziert möglich sind.
- Modellansicht, keine virtuellen Laborgeräte.

## Querverweise (bereits implementiert)

- [Längsfeld](https://kn-rbg.github.io/Physik_Magnetfeld/simulationen/08_elektrisches_laengsfeld/)
- [Querfeld](https://kn-rbg.github.io/Physik_Magnetfeld/simulationen/09_elektrisches_querfeld/)
- [Braun’sche Röhre](https://kn-rbg.github.io/Physik_Magnetfeld/simulationen/10_braunsche_roehre/)
- [Fadenstrahlrohr und e/m](https://kn-rbg.github.io/Physik_Magnetfeld/simulationen/12_fadenstrahlrohr/)

Keine Duplikation dieser Simulationen. Kapitel 1.1 ist Wiederholung und zunächst ohne eigene neue Simulation eingeplant. Eine zusätzliche Grundlagen-Sammlung (einfache Stromkreise) kann später bei Bedarf ergänzt werden.

## Verbindliche Standards (analog zum Magnetfeldprojekt)

- Deutschsprachig; Kursstufe; Python und HTML.
- Zunächst Python entwickeln und praktisch prüfen, anschließend die HTML-Version erstellen und abgleichen.
- Dezimalkomma; wissenschaftliche Schreibweise als Mantisse · 10 mit hochgestelltem Exponenten; SI-Vorsilben bevorzugen.
- Physikalische Größen kursiv, Einheiten und beschreibende Indizes aufrecht. Indizes und Exponenten stets typografisch korrekt im LaTeX-Stil (auch in Bedienelementen, Formeln und Messwertanzeigen); insbesondere keine Unterstriche im sichtbaren Text und keine uneinheitlichen Unicode-Ersatzzeichen. Python: MathText; HTML: mathematische Darstellung bzw. echte Tief-/Hochstellung.
- Sinnvolle Parameterregler, Reset, zuschaltbare Vektoren/Feldlinien/Diagramme, direkte Messwertanzeige, soweit sinnvoll.
- Jeder numerische Parameterregler erhält in Python und HTML zusätzlich ein synchronisiertes direktes Eingabefeld mit Einheit. Dezimalkomma und Dezimalpunkt zulassen, Übernahme mit Enter bzw. beim Verlassen des Feldes; ungültige oder außerhalb des zulässigen Bereichs liegende Eingaben abfangen. Auflösung und Wertebereiche passend zur jeweiligen physikalischen Größe wählen; Änderungen durch Regler, Eingabefeld, Diagramm oder Reset synchronisieren.
- Gemeinsame physikalische Modellannahmen und Referenztests; idealisierte Modelle ausdrücklich kennzeichnen.
- Feldlinien: richtige Richtung, plausible Start- und Endpunkte, Randfälle und Neutralpunkte prüfen. Keine künstlich im freien Raum endenden Linien (außer Bildrand bzw. geeigneter Grenzfall).
- Vor Freigabe: fachliche Prüfung, Grenzfälle, Bedienbarkeit, Layout bei üblichen Bildschirmgrößen, Vergleich Python/HTML und reale Praxistests.
- Bestehende Simulationen zum Längsfeld, Querfeld und zur Braun’schen Röhre bleiben im Magnetfeldprojekt und werden nur verlinkt.
- Veröffentlichung über GitHub Pages und verbindliche Aktualisierung des zentralen Portals (`KN-RBG/Physik_Simulationen`) **bei jeder fertiggestellten Simulation bzw. aktualisierten öffentlichen Version**: unmittelbar nach der HTML-Erstellung/Veröffentlichung die passenden Python- und HTML-Links in `daten/simulationen.json` eintragen bzw. ersetzen, QR-Code (Anzeige und SVG-Download) auf die aktuelle Browser-URL ausrichten, Prüfstatus korrekt angeben und die sichtbare Kachel sowie beide Links und QR-Ziel kontrollieren. Bestehende IDs und alte URLs für Arbeitsblätter erhalten; veraltete Browser-Versionen nach Möglichkeit mit Weiterleitung auf die aktuelle Version versehen. Noch nicht abgeschlossene Python-Erprobungen bleiben auf der Projektübersicht verlinkt; zentrale Portalaufnahme spätestens mit der HTML-Version. Änderungen an veröffentlichten Dateien berücksichtigen; keine parallelen alten Kacheln.

## Fachliche Modellentscheidungen

- Elektrostatik: Feldlinien geben die lokale Kraft auf eine positive Probeladung an; bewegte Ladungen können davon abweichende Bahnen beschreiben. Elektrostatische Feldlinien sind nicht geschlossen; Feldlinienbilder und Pfeildichten sind qualitativ, insbesondere zweidimensionale Schnitte dreidimensionaler Felder.
- Leitende Oberflächen im elektrostatischen Gleichgewicht sind Äquipotenzialflächen; das elektrostatische Feld im Leiter ist null. Ein geschlossener Hohlraum ohne eingeschlossene Ladungen ist feldfrei. Endliche Platten und Leiter im Randbereich nicht mit unwirksamen Punktladungsmodellen gleichsetzen.
- Konventionen für Spannungsrichtung, Ladungsvorzeichen und Energiearbeit explizit dokumentieren. Bei Kondensatoren getrennte Betriebsfälle Q konstant und U konstant. Formel für Plattenanziehung aus dem Feld der jeweils gegenüberliegenden Platte bzw. aus konsistenter Energiebilanz ableiten.
- Näherungen und Einheiten prüfen. Beim Millikan-Modell Auftrieb und Stokes-Reibung berücksichtigen; Kleintröpfchen-Korrektur ggf. als ausdrücklich gekennzeichnete Erweiterung.

## Virtuelle Experimente

Zurückgestellt. Physikalische Modell-Simulationen der Praktikumsthemen sind Bestandteil des Plans; keine Simulation realer Geräteoberflächen, kein Labor-Nachbau. Sofern später Messdatenfunktionen ergänzt werden, werden die Daten als simuliert gekennzeichnet.

## Nächster Schritt

1. Skriptbezogene Implementierung abgeschlossen. Offene HTML-Praxistests 02 bis 06, 08 sowie 10 bis 18 nach Bedarf durchführen; Vertiefungen 19–21 vorerst nicht entwickeln.
2. GitHub Pages aktivieren bzw. Veröffentlichung prüfen; zentrale Portalverlinkung und QR-Codes nach Freigabe aktualisieren, alte URLs erhalten.
