# Dokumentation fem2d

*AI-Disclaimer: this document has been created with the help of Claude Opus 5.5. Claude helped with the wording, with correcting mistakes and with the translation, but the content and structure has otherwise been created, edited and supervised by humans.*

Diese Doku erklärt, wie das Programm `fem2d` die Poisson-Gleichung $-\Delta u = f$ auf einem Dreiecksgitter löst. Zunächst folgen die theoretischen Grundlagen bis $Az = b$, dann eine Rechnung von Hand, und als letztes der Algorithmus, wobei der passende Code aus `src/main.cc` entsprechend dabei steht. Am Ende sind die einzelnen Dateien des Programms und ein paar Beispiele zum Ausprobieren aufgeführt.

Kompass:
- Programm bauen und starten: siehe `README.md`
- Weg von der `.geo` bis zu ParaView: siehe `docs/pipeline.md`

## 0. Was das Programm kann

`fem2d` liest ein Dreiecksgitter von Gmsh ein, stellt daraus mit linearen Hutfunktionen (P1-Elemente) das Gleichungssystem $Az = b$ auf, löst es und schreibt die Lösung als `.vtk` für ParaView raus. Im jetzigen Stand gilt dabei:
- $k = 1$, wir lösen also nur $-\Delta u = f$
- auf dem ganzen Rand ist $u = 0$ vorgegeben (homogene Dirichlet-Bedingung); andere Randwerte oder Neumann-Ränder sind noch nicht eingebaut
- $f$ wird als Lambda oben in `src/main.cc` festgelegt und nicht aus einer Datei gelesen, d.h. für ein anderes $f$ muss man neu bauen
- gelesen werden nur ASCII-Dateien im Gmsh-Format 2.x oder 4.x

## 1. Mathematischer Hintergrund und Problemformulierung

Wir wollen die PDE $-\nabla\cdot(k\nabla u)=f$ bzw. $-\Delta u=f$ für $k = 1$ mit einer gegebenen Quellfunktion $f$ und $u = 0$ auf dem Rand lösen; damit untersuchen wir ein Skalarfeld in einem vorgegebenen Mesh und unter Berücksichtigung von lokalen Besonderheiten. $u$ können wir allgemein nicht direkt ausrechnen, aber annähern.

Dafür verwenden wir Hutfunktionen. Zu jedem Knoten $i$ des Gitters gehört eine Funktion $\varphi_i$ mit

$$\varphi_i\in C^0(\overline\Omega),\qquad \varphi_i\big|_T\in\mathbb{P}_1\ \ \forall\,T\in\mathcal{T}_h,\qquad \varphi_i(x_j)=\delta_{ij}=\begin{cases}1 & i=j\\ 0 & i\neq j\end{cases}$$

Sie ist auf dem ganzen Gebiet $\overline\Omega$ stetig, auf jedem Dreieck $T$ ein lineares Polynom $a + bx + cy$ und damit eine flache, schräge Ebene, und sie liegt am eigenen Knoten $i$ auf Höhe 1 und an allen anderen Knoten des Gitters auf 0.

![Abbildung](img/hutfunktion.png)

Aus den Hutfunktionen setzen wir die Näherung

$$u_h=\sum_j z_j\,\varphi_j$$

zusammen, wobei die Knotenwerte $z_j=u_h(x_j)$ das sind, was das Programm am Ende berechnet.

In $-\Delta u=f$ können wir $u_h$ nicht direkt einsetzen, weil die zweiten Ableitungen einer stückweise linearen Funktion 0 bzw. nicht definiert sind. Deshalb verwenden wir die schwache Form, in der nur die ersten Ableitungen vorkommen,

$$\int_\Omega\nabla u_h\cdot\nabla\varphi_i\,dx=\int_\Omega f\varphi_i\,dx$$

Das gibt für jeden Knoten $i$ eine Gleichung und zusammen das lineare Gleichungssystem

$$Az = b,\qquad A_{ij}=\int_\Omega \nabla\varphi_i\cdot\nabla\varphi_j\,dx,\qquad b_i=\int_\Omega f\varphi_i\,dx$$

## 2. Beispielrechnung von Hand

Bevor wir zum allgemeinen Fall kommen, rechnen wir $Az = b$ einmal an einem kleinen Gitter mit 9 Knoten $A'$ bis $I'$ durch, das aus acht rechtwinkligen Dreiecken mit Katheten der Länge $h$ besteht.

![Abbildung](img/testmesh.png)

Da alle Dreiecke deckungsgleich sind, reicht es, ein Referenzdreieck mit dem rechten Winkel bei $(0, 0)$ und den anderen Ecken bei $(h, 0)$ und $(0, h)$ zu betrachten. Die drei Hutfunktionen darauf sind

$$\varphi_0 = 1 - \tfrac{1}{h}x - \tfrac{1}{h}y,\qquad \varphi_1=\tfrac1h x,\qquad \varphi_2=\tfrac1h y$$

mit den Gradienten $\nabla\varphi_0=\left(-\tfrac1h,\ -\tfrac1h\right)$, $\nabla\varphi_1=\left(\tfrac1h,\ 0\right)$ und $\nabla\varphi_2=\left(0,\ \tfrac1h\right)$.

Weil die Gradienten auf dem Dreieck konstant sind, wird jedes Integral zu Wert mal Fläche $|T|=\tfrac{h^2}{2}$, und für die lokale Matrix folgt

$$A^{\text{lok}}_{ab}=|T|\,\nabla\varphi_a\cdot\nabla\varphi_b,\qquad A^{\text{lok}}=\begin{pmatrix}1&-\tfrac12&-\tfrac12\\-\tfrac12&\tfrac12&0\\-\tfrac12&0&\tfrac12\end{pmatrix}$$

Der rechte Winkel bekommt auf der Diagonale 1, die spitzen Ecken ½, die Einträge entlang der Katheten −½ und der Eintrag entlang der Hypotenuse 0.

Ein globaler Eintrag $A_{ij}$ ist die Summe der passenden lokalen Einträge aller Dreiecke, die beide Knoten $i$ und $j$ enthalten,

$$A_{ij}=\sum_{T\ni i,j}A^{\text{lok},T}_{ab}$$

wobei $a$ und $b$ die lokalen Nummern (0, 1, 2) der beiden Knoten im jeweiligen Dreieck sind. Für den Mittelknoten $E'$ ergibt das Aufsummieren der sechs Dreiecke um ihn herum den Diagonaleintrag 4 und −1 zu den Nachbarn $B'$, $D'$, $F'$ und $H'$.

![Abbildung](img/globale_matrix.png)

Für konstantes $f$ ist $\iint_T\varphi_a\,dx\,dy$ das Volumen einer Pyramide mit Grundfläche $|T|$ und Höhe 1, sodass jede Ecke lokal $f\cdot\tfrac{|T|}{3} = f\cdot\tfrac{h^2}{6}$ bekommt. Da $E'$ in sechs Dreiecken liegt, ist $b_{E'} = fh^2$.

Mit allen Randwerten 0 bleibt aus der Zeile $E'$ von $Az = b$ nur

$$4z_{E'}=fh^2\quad\Rightarrow\quad z_{E'}=\tfrac{fh^2}{4}$$

-> Dieses Ergebnis eignet sich als Testfall für das Programm; auf dem Einheitsquadrat mit $h = 0.5$ und $f = 1$ muss am Mittelknoten $z_{E'} = 0.0625$ herauskommen, wobei die passende Mesh-Datei noch angelegt werden muss.

## 3. Lokale Matrix für ein beliebiges Dreieck

In einem Gitter von Gmsh sieht jedes Dreieck anders aus. Deshalb berechnet das Programm die lokalen Beiträge nicht mit einer einzelnen Formel für die Koordinaten jedes Dreiecks, sondern bildet das Referenzdreieck auf jedes reale Dreieck ab.

### Referenzdreieck und Basisfunktionen

Das Referenzdreieck ist

$$\hat T=\{(\hat x_1,\hat x_2):\hat x_1\geq 0,\ \hat x_2\geq 0,\ \hat x_1+\hat x_2\leq 1\}$$

mit den Ecken $\hat y^0=(0,0)$, $\hat y^1=(1,0)$ und $\hat y^2=(0,1)$. Dazu gehören die linearen Basisfunktionen

$$\hat\varphi_0(\hat x)=1-\hat x_1-\hat x_2,\qquad
\hat\varphi_1(\hat x)=\hat x_1,\qquad
\hat\varphi_2(\hat x)=\hat x_2.$$

Jede Funktion ist an ihrer eigenen Ecke 1 und an den beiden anderen Ecken 0. Ihre konstanten Gradienten sind entsprechend

$$\hat\nabla\hat\varphi_0=(-1,-1),\qquad
\hat\nabla\hat\varphi_1=(1,0),\qquad
\hat\nabla\hat\varphi_2=(0,1).$$

Diese Definitionen entsprechen `T_reference`, `phi_0`, `phi_1`, `phi_2` und `Gradients` in `src/main.cc`.

### Abbildung auf ein Gitterdreieck

Für ein Dreieck mit den globalen Eckkoordinaten $y^0=(x_0,y_0)$, $y^1=(x_1,y_1)$ und $y^2=(x_2,y_2)$ bildet die Abbildung

$$\mu_T(\hat x)=B_T\hat x+b_T,\qquad
B_T=\begin{pmatrix}x_1-x_0&x_2-x_0\\y_1-y_0&y_2-y_0\end{pmatrix},\qquad
b_T=\begin{pmatrix}x_0\\y_0\end{pmatrix}$$

das Referenzdreieck auf $T$ ab. Die Basisfunktion auf dem realen Dreieck ist $\varphi_i=\hat\varphi_i\circ\mu_T^{-1}$. Nach der Kettenregel wird ihr Gradient mit der invers transponierten Abbildungsmatrix transformiert:

$$\nabla\varphi_i=B_T^{-T}\hat\nabla\hat\varphi_i.$$

Die Determinante von $B_T$ skaliert Flächenintegrale: $dx=|\det B_T|\,d\hat x$. Der Code verlangt eine positive Determinante. Daher müssen die Dreiecksecken gegen den Uhrzeigersinn nummeriert sein; degenerierte oder anders orientierte Dreiecke werden abgewiesen.

### Quadratur und lokale Beiträge

Auf dem Referenzdreieck verwendet der Code die drei Quadraturpunkte

$$\hat x^1=(\tfrac16,\tfrac16),\qquad
\hat x^2=(\tfrac23,\tfrac16),\qquad
\hat x^3=(\tfrac16,\tfrac23)$$

mit jeweils dem Gewicht $\hat w_q=\tfrac16$. Diese Regel ist für Polynome bis zum Grad 2 exakt. Die Punkte werden mit $\mu_T$ auf das jeweilige Gitterdreieck abgebildet; dort wertet das Programm $K$ und $f$ aus.

Mit $G_i=\nabla\varphi_i$ und $x_q=\mu_T(\hat x^q)$ berechnet der Code die lokale Steifigkeitsmatrix durch

$$E_{ij}\approx\sum_{q=1}^3 \hat w_q\,K(x_q)\,(G_i\cdot G_j)\,\det(B_T).$$

Die rechte Seite wird mit denselben Punkten und Gewichten angenähert:

$$r_i\approx\sum_{q=1}^3 \hat w_q\,f(x_q)\,\hat\varphi_i(\hat x^q)\,\det(B_T).$$

Für konstantes $K$ ist der Integrand der Steifigkeitsmatrix konstant, sodass die Quadratur dieses Integral exakt berechnet. Bei nichtpolynomialem oder höhergradigem $K$ beziehungsweise $f$ liefert die Quadratur eine Näherung.

Beim Zusammensetzen in das globale Gleichungssystem werden $E_{ij}$ und $r_i$ den globalen Knotennummern des Dreiecks zugeordnet und zu den bisherigen Beiträgen addiert:

$$A_{T[i],T[j]}\mathrel{+}=E_{ij},\qquad b_{T[i]}\mathrel{+}=r_i.$$

So entsteht aus den Beiträgen aller Dreiecke das globale System $Az=b$.


## 4. Ablauf des Programmes

Der Ablauf in `src/main.cc` folgt nach dem vorgegebenen Algorithmus von Prof. Dr. Bastian.

### 4.0 Eingabe
`fem2d` wird mit dem Pfad zur `.msh` und optional dem Pfad für die Ausgabe aufgerufen, z.B.
```bash
./build/fem2d meshes/disk.msh results/disk.vtk
```
Ohne zweiten Pfad landet das Ergebnis in `results/squaresolution.vtk`. Der Mesh-Reader macht aus der Datei ein `fem::Mesh` mit den Knotenkoordinaten `points`, den Dreiecken `triangles` als je drei Knotennummern (ab 0 gezählt) und der Liste `on_boundary`, die für jeden Knoten angibt, ob er auf dem Rand liegt:
```cpp
const fem::Mesh mesh = fem::read_gmsh_msh(argv[1]);
const auto& points = mesh.points;
const auto& triangles = mesh.triangles;
```

### 4.1 Initialisierung
Zunächst wird das referenze Dreieck `T_reference`, die basis functionen `phi_0`, `phi_1`, `phi_2`, sowie die gradienten `Gradients` definiert.
```cpp
const hdnum::DenseMatrix<double> T_reference = {{0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}};
auto phi_0 = [](const auto& x) { return 1.0 - x[0] - x[1]; };
auto phi_1 = [](const auto& x) { return x[0]; };
auto phi_2 = [](const auto& x) { return x[1]; };
```
```cpp
const hdnum::DenseMatrix<double> Gradients = {{-1.0, -1.0}, { 1.0,  0.0}, { 0.0,  1.0}};
```
Danach werden die drei quadratur punkte und ihre gewichte, sowie die integral Näherung definiert. 
```cpp
const hdnum::DenseMatrix<double> x_hat = {{1.0 / 6.0, 1.0 / 6.0}, {2.0 / 3.0, 1.0 / 6.0}, {1.0 / 6.0, 2.0 / 3.0}};
const hdnum::Vector<double> w = {1.0 / 6.0, 1.0 / 6.0, 1.0 / 6.0};      
```
```cpp   
const std::size_t n_quad = x_hat.rowsize();
auto approximate_integral = [&w, n_quad](const hdnum::Vector<double>& values) {
  double sum = 0.0;
  for (std::size_t q = 0; q < n_quad; q++)
    sum += w[q] * values[q];
  return sum;
};
```
Die globale Matrix `A` wird als eine sparce matrix von HDNUM gespeichert. Dafür wird ein mal durch die Punkt Paare aller Dreicke gegangen und das entsprechende Matrizenelement wird gespeichert. Alle Elemente die nicht vorkommen sind null und mussen nicht berücksichtigt werden.
```cpp
for (const auto& T : triangles)     
  for (int i = 0; i < 3; i++)
    for (int j = 0; j < 3; j++)
      builder.addEntry(T[i], T[j]);
```

eventuelles ToDo: mal ein vergleich machen zwischen beiden implementierungsformen, wie viel schneller das ist.

### 4.2 Matrizengenerierung
Das Programm geht einmal durch alle Dreiecke, berechnet für jedes die lokale 3x3-Matrix und den lokalen 3er-Vektor wie in 3. und addiert die Werte an die passenden Stellen der globalen Matrix und von $b$, wobei `T[i]` die lokale Nummer $i$ in die globale Knotennummer übersetzt:
```cpp
for (int i = 0; i < 3; i++) {
  auto a = T[i];
  B[a] += c;
  for (int j = 0; j < 3; j++) {
    auto b = T[j];
    A_loc[i][j] = (beta[i] * beta[j] + gamma[i] * gamma[j]) / (4.0 * area);
    builder[a][b] += A_loc[i][j];
  }
}
```

### 4.3 Randbehandlung
Für jeden Randknoten wird seine Zeile durch eine Einheitszeile ersetzt und $b_i = 0$ gesetzt, sodass die Gleichung für diesen Knoten $z_i = 0$ ist. Zusätzlich setzt der Code die Spalte des Knotens auf 0, damit $A$ symmetrisch bleibt (wobei das nur erlaubt ist, weil der Randwert 0 ist; bei einem Randwert $g \neq 0$ müsste vorher für jeden Nachbarn $j$ der Wert $A_{ji}\,g$ von $b_j$ abgezogen werden):
```cpp
for (std::size_t i = 0; i < N; i++) {
  if (on_boundary[i]) {
    B[i] = 0.0;
    for (auto& [j, value] : builder[i]) {
      value = 0.0;
      builder[j][i] = 0.0;
    }
    builder[i][i] = 1.0;
  }
}
```

### 4.4 Lösen und Ausgabe
Nach dem Einfrieren mit `builder.build()` wird $Az = b$ mit der LU-Zerlegung für Sparse-Matrizen aus hdnum gelöst und die Lösung für ParaView rausgeschrieben:
```cpp
auto A = builder.build();
auto LU = hdnum::sparseLUDecomposition(A);
z = hdnum::sparseLUSolver(LU, B);
fem::write_vtk(output, mesh, z);
```

## 5. Dateien und Funktionen

| Datei                        | Inhalt                                                                                                                                                                                                                                                      |
| ---------------------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- |
| `include/fem/mesh.hh`        | Struktur `fem::Mesh` mit `points` (Koordinaten $x$, $y$ aller Knoten), `triangles` (je drei Knotennummern pro Dreieck, ab 0 gezählt) und `on_boundary` (für jeden Knoten `true`, wenn er auf dem Rand liegt)                                                |
| `include/fem/mesh_reader.hh` | `fem::read_gmsh_msh(pfad)` liest eine ASCII-Datei im Gmsh-Format 2.x oder 4.x und gibt ein `fem::Mesh` zurück; als Randknoten zählen alle Knoten auf einer Randkante (Elementtyp 1) und bei einer fehlerhaften Datei wird ein `std::runtime_error` geworfen |
| `include/fem/vtk_writer.hh`  | `fem::write_vtk(pfad, mesh, u)` schreibt Gitter und Knotenwerte als Legacy-VTK, das ParaView öffnen kann (`u` beschreibt in ParaView standardgemäß das Feld)                                                                                                |
| `src/main.cc`                | Hauptprogramm mit Wahl von $f$, Assembly, Randbehandlung, Lösen und Ausgabe (siehe 4.)                                                                                                                                                                      |
| `meshes/`                    | `.geo`-Dateien und kleine `.msh`-Dateien für die Beispiele                                                                                                                                                                                                  |
| `tests/`                     | kleine Tests, u.a. für den Mesh-Reader                                                                                                                                                                                                                      |
| `external/hdnum`             | hdnum als Git-Submodul                                                                                                                                                                                                                                      |

## 6. Beispiele

In `src/main.cc` steht für jedes Beispiel ein eigenes $f$; man kommentiert das gewünschte ein und die anderen aus, baut neu und startet das Programm mit dem passenden Mesh. Zu jedem Beispiel ist die exakte Lösung bekannt, sodass man das Ergebnis in ParaView damit vergleichen kann:

| Gebiet | Mesh | exakte Lösung $u$ | Quellfunktion $f$ |
|---|---|---|---|
| Einheitsquadrat | `meshes/square.msh` | $\sin(\pi x)\sin(\pi y)$ | $2\pi^2\sin(\pi x)\sin(\pi y)$ |
| Einheitskreis | `meshes/disk.msh` | $1 - x^2 - y^2$ | $4$ |
| L-Gebiet | `meshes/l_shape.msh` | $p(x)\,p(y)$ mit $p(t) = t(1-t)(t-0.5)$ | $-\big(p''(x)\,p(y)+p(x)\,p''(y)\big)$ |

Als Übung bietet sich an, $h$ in der `.geo` zu halbieren und zu beobachten, wie schnell sich die Näherung der exakten Lösung annähert, was an die Fehlerordnung aus Part 3 der Folien [falls vorhanden] anschließt.
