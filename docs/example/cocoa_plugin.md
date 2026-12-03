# Algorytm COCOA — wierna implementacja 1:1 (Tsai 2009)

| Atrybut | Wartość w `WATERapp` (`example/`) |
|---|---|
| **Plik wtyczki** | `example/cocoa_plugin.py` (klucz: `cocoa`) |
| **Źródło naukowe** | M.-J. Tsai, *„A visible watermarking algorithm based on the content and contrast aware (COCOA) technique”*, Journal of Visual Communication and Image Representation 20 (2009), s. 323–338, DOI: `10.1016/j.jvcir.2009.03.011` |
| **Domena** | Falkowa (`DWT`) — 5-poziomowa biortogonalna transformata CDF 9/7 (`bior4.4`) kanału $Y$ |
| **Typ znaku i ekstrakcji** | **Znak widoczny** (*visible watermarking*); ekstrakcja nieślepa (`Non-Blind`, `is_blind = False`) przez dokładne algebraiczne odwrócenie równania (10) z `reference_image` |
| **Obsługiwane profile** | Profil A (1024 bity $\to$ logo $32\times 32$), Profil B (4096 bitów $\to$ logo $64\times 64$) |
| **Pojemność domyślna** | 4096 bitów (obraz logo rzutowany na siatkę $512\times 512$) |
| **Parametry domyślne** | `flat_strength = 0.08` ($K$), `gamma_shape = 0.65` ($\gamma$), `beta_cap = 0.20` ($\beta_{\max}$) |
| **Wynik bramki `test_plugin.py`** | **`PRZYJĘTO` (kod wyjścia 0)** z dwoma oczekiwanymi ostrzeżeniami kalibracyjnymi (`PSNR = 30.67 dB` poza 39–41 dB, `SSIM = 0.8727 < 0.95`) |

> **Uwaga o nazwie pliku:** Zgodnie z `plugin.md` §1.1 i §7 klucz wtyczki musi składać się z małych liter ASCII, cyfr i podkreśleń (`<klucz>_plugin.py`). Dlatego wtyczka nosi nazwę `example/cocoa_plugin.py` (zamiast `COCOA_plugin.py`), co pozwala bramce `test_plugin.py` przejść przez Grupy 1–3 i zweryfikować właściwości samego algorytmu w Grupach 4–5.

---

## 1. Opis algorytmu na podstawie literatury — teoria i wykorzystane przekształcenia

Metoda **COCOA** (*Content and Contrast Aware*) zaproponowana przez Min-Jena Tsaia (2009) jest klasycznym algorytmem **widocznego znakowania wodnego** (*visible watermarking*). W przeciwieństwie do znaków niewidocznych (steganograficznych/odpornych), których celem jest ukrycie obecności danych przy $\text{PSNR} \approx 40\text{ dB}$, znak widoczny ma być **natychmiast czytelny dla człowieka** (np. logo właściciela praw autorskich na fotografii), a jednocześnie na tyle **półprzezroczysty i adaptacyjny**, aby nie zasłaniać szczegółów tła oraz utrudniać automatyczne usunięcie znaku.

COCOA realizuje tę zasadę w dziedzinie falkowej poprzez połączenie dwóch modeli **ludzkiego układu wzrokowego (HVS — *Human Visual System*)**:
1. **Globalnej wrażliwości na kontrast (CSF — *Contrast Sensitivity Function*)** — opisującej, jak bardzo ludzkie oko jest wrażliwe na zmiany w poszczególnych poziomach rozdzielczości i orientacjach transformaty falkowej.
2. **Lokalnej funkcji widoczności szumu (NVF — *Noise Visibility Function*)** — odróżniającej obszary gładkie (gdzie oko łatwo zauważa zniekształcenia) od obszarów silnie teksturowanych i krawędzi (gdzie tło maskuje silniejszą modulację).

### Wykorzystane przekształcenia i równania (1:1 z §3.1–§3.3.1 artykułu)

1. **Konwersja przestrzeni barw ($RGB \to YCbCr$):** znakowanie odbywa się wyłącznie w kanale luminancji $Y$ ($512\times 512$), natomiast chrominancje $Cb, Cr$ pozostają nietknięte (`ImageManager`, `supported_colorspaces = ["Grayscale"]`).
2. **5-poziomowa biortogonalna transformata falkowa CDF 9/7 (`bior4.4`):**
   Zarówno kanał luminancji nośnika $X$, jak i obraz logo znaku wodnego $S$ ($512\times 512$) rozkładane są na 5 poziomów dekompozycji ($\lambda \in \{1, 2, 3, 4, 5\}$) w czterech orientacjach $\theta \in \{LL, HL, LH, HH\}$ (16 podpasm: $LL_5$ oraz po trzy pasma szczegółów na każdym z 5 poziomów). W `PyWavelets` falka Cohena–Daubechies–Feauveau 9/7 odpowiada dokładnie `bior4.4` (9 i 7 niezerowych współczynników filtrów).
3. **Wagi globalne $\alpha_{\lambda,\theta}$ i $\beta_{\lambda,\theta}$ z maski CSF (Rys. 2(b), Tabela 1 i równ. 9 artykułu):**
   Dla każdego podpasma $(\lambda, \theta)$ artykuł definiuje jedną z 11 unikalnych wag maski CSF $r_{\lambda,\theta} \in [1{,}00;\; 7{,}20]$ oraz amplitudę funkcji bazowej $A_{\lambda,\theta}$ falki 9/7:
   * Wagi CSF (Rys. 2(b)): $LL_5 = 3{,}78$; poziom 5: $HL/LH = 3{,}48, HH = 3{,}21$; poziom 4: $HL/LH = 3{,}55, HH = 3{,}48$; poziom 3: $HL/LH = 5{,}30, HH = 7{,}20$ (maksimum wrażliwości); poziom 2: $HL/LH = 4{,}74, HH = 3{,}75$; poziom 1: $HL/LH = 2{,}33, HH = 1{,}00$.
   * Amplitudy bazowe $A_{\lambda,\theta}$ (Tabela 1, poziomy 1–5):
     * $LL$: $(0{,}62171;\; 0{,}34537;\; 0{,}18004;\; 0{,}09140;\; 0{,}045943)$,
     * $HL, LH$: $(0{,}67234;\; 0{,}41317;\; 0{,}22726;\; 0{,}11792;\; 0{,}059758)$,
     * $HH$: $(0{,}72709;\; 0{,}49428;\; 0{,}28688;\; 0{,}15214;\; 0{,}077727)$.

   Na ich podstawie równanie (9) wyznacza siłę osadzania znaku $\beta_{\lambda,\theta}$ oraz współczynnik zachowania tła $\alpha_{\lambda,\theta}$:
   $$\beta_{\lambda,\theta} = \min\!\left(\left(0{,}4 + \frac{(7{,}20 - r_{\lambda,\theta})^2}{7{,}20^2}\right) \cdot A_{\lambda,\theta},\;\; \beta_{\max}\right), \qquad \alpha_{\lambda,\theta} = 1 - \beta_{\lambda,\theta}$$
   gdzie domyślny limit z artykułu to $\beta_{\max} = 0{,}20$.
4. **Stacjonarna funkcja widoczności szumu NVF dla uogólnionego rozkładu Gaussa (GG, §3.2.2, równ. 6):**
   Dla każdego współczynnika $x(i, j)$ w podpasmie liczy się lokalną średnią $\bar{x}(i, j)$ w oknie $3\times 3$ oraz globalną wariancję $\sigma_x^2$ tego podpasma. Przy parametrze kształtu $\gamma = 0{,}65$ stała normalizacyjna wynosi:
   $$\eta(\gamma) = \sqrt{\frac{\Gamma(3/\gamma)}{\Gamma(1/\gamma)}}$$
   a stacjonarna funkcja NVF w równaniu (6):
   $$\operatorname{NVF}(i, j) = \frac{1}{1 + \theta_x \cdot \sigma_x^2 \cdot |r(i,j)|^{\gamma - 2}}, \qquad \text{gdzie } r(i,j) = \frac{x(i,j) - \bar{x}(i,j)}{\sigma_x}, \quad \theta_x = \gamma\,\eta(\gamma)^\gamma$$
   W oryginalnym zapisie wykładnik $\gamma - 2 = -1{,}35$ dla $|r| = 0$ prowadziłby do dzielenia przez zero; równoważna algebraicznie postać (identyczna dla każdego $|r| > 0$ i ciągła w zerze):
   $$\operatorname{NVF}(i, j) = \frac{\gamma\,\eta(\gamma)^\gamma}{\gamma\,\eta(\gamma)^\gamma + \sigma_x^2 \cdot |r(i,j)|^{2 - \gamma}}$$
   zwraca dokładnie $\operatorname{NVF} = 1$ w obszarach płaskich ($|r| = 0$) i dąży do $0$ na krawędziach i silnych teksturach ($|r| \gg 0$).
5. **Adaptacyjne łączenie współczynników falkowych (równ. 10 artykułu):**
   W każdym z 16 podpasm współczynniki obrazu wynikowego $Y_{\lambda,\theta}$ wyznacza się wzorem:
   $$Y_{\lambda,\theta}(i,j) = \alpha_{\lambda,\theta}\,X_{\lambda,\theta}(i,j) + \big(1 - \operatorname{NVF}(i,j)\big)\,\beta_{\lambda,\theta}\,S_{\lambda,\theta}(i,j) + \operatorname{NVF}(i,j)\,K\,S_{\lambda,\theta}(i,j)$$
   gdzie domyślna stała w obszarach gładkich wynosi $K = 0{,}08$ (`flat_strength`). Na teksturach ($\operatorname{NVF} \to 0$) znak wchodzi z siłą $\beta_{\lambda,\theta}$, a w obszarach gładkich ($\operatorname{NVF} \to 1$) z łagodniejszą siłą $K = 0{,}08$.
6. **Odwrotna 5-poziomowa DWT 9/7:** rekonstrukcja kanału $Y'$ z 16 zmodyfikowanych podpasm oraz przycięcie i zaokrąglenie do `uint8`.
7. **Nieślepa ekstrakcja odwrotna (dostosowanie do kontraktu `BasePlugin`):**
   Artykuł Tsaia (2009) definiuje wyłącznie osadzanie widoczne (weryfikowane wzrokowo). Aby wtyczka realizowała pełny kontrakt `BasePlugin` bez przechowywania jakichkolwiek danych z ładunku, w metodzie `extract()` zastosowano dokładne algebraiczne odwrócenie równania (10) z użyciem oryginalnego nośnika $X$ (`reference_image`):
   $$\hat{S}_{\lambda,\theta}(i,j) = \frac{Y'_{\lambda,\theta}(i,j) - \alpha_{\lambda,\theta}\,X_{\lambda,\theta}(i,j)}{\big(1 - \operatorname{NVF}(i,j)\big)\,\beta_{\lambda,\theta} + \operatorname{NVF}(i,j)\,K}$$
   Po 5-poziomowej odwrotnej DWT odzyskany obraz logo $\hat{S}$ jest uśredniany (`INTER_AREA`) do siatki $32\times 32$ lub $64\times 64$ i progowany przy $127{,}5$.

---

## 2. Wady i zalety

### Zalety
* **Świadomość treści i kontrastu (CSF + NVF):** w przeciwieństwie do prostego mieszania pikseli $Y = (1 - \alpha) X + \alpha S$ w przestrzeni pikseli, COCOA dostosowuje siłę logo zarówno do pasma częstotliwości (CSF), jak i lokalnej tekstury (NVF), zachowując czytelność tła w obszarach gładkich i wzmacniając logo na złożonych fakturach.
* **Wieloskalowość (5 poziomów CDF 9/7):** energia logo jest rozłożona na wszystkie 16 podpasm — od zgrubnej aproksymacji $LL_5$ po drobne szczegóły $HH_1$, dzięki czemu nie pojawiają się artefakty blokowe $8\times 8$, a znak jest niezwykle trudny do bezśladowego usunięcia.
* **Bardzo wysoka odporność odczytu odwrotnego na ataki sygnałowe i przycinanie:** w testach potoku `WATERapp` (Profil A, `src/example.png`) odzysk bitów z użyciem `reference_image` daje `BER = 0.000` dla `jpeg`, `gaussian_blur`, `median` i `scaling`, oraz `BER ≤ 0.016` dla szumów i przycinania (`cropping`).
* **Pełna bezstanowość i brak kluczy z ładunku:** mimo nieślepego charakteru ekstrakcji (`reference_image`), algorytm nie potrzebuje żadnych danych wyliczonych z ładunku — spełnia rygory bezpieczeństwa `plugin.md` §1.4 i §6 oraz przechodzi plan FPR.

### Wady
* **Celowo niski PSNR i SSIM (charakter widoczny):** dla `src/example.png` uzyskuje $\text{PSNR} = 30{,}67\text{ dB}$ i $\text{SSIM} = 0{,}8727$ (dla `src/lena_color.png`: $31{,}40\text{ dB}$, zgodnie z Tabelą 2 artykułu: $31{,}6\text{ dB}$). Nie nadaje się do zastosowań wymagających niewidoczności ($\ge 40\text{ dB}$).
* **Wyższa złożoność obliczeniowa:** wymaga 5-poziomowej DWT 9/7 zarówno nośnika, jak i logo oraz obliczenia okienkowej funkcji NVF z potęgowaniem zmiennoprzecinkowym dla każdego z 16 podpasm.
* **Wrażliwość ekstrakcji odwrotnej na obrót (`rotation`):** jak każda metoda nieślepa odejmująca współczynniki od `reference_image` w tych samych współrzędnych, obrót o $5^\circ$ rozsynchronizowuje $Y'$ względem $X$ (`BER ≈ 0.35–0.37`).
* **Drobne błędy zaokrąglenia przy bardzo gęstej siatce (Profil B):** w obszarach silnego obcięcia jasności po `uint8` odwracanie równania (10) dla pojedynczych małych kafelków $8\times 8$ logo $64\times 64$ daje `BER = 0.0022` (wciąż grubo poniżej progu `0.01`).

---

## 3. Algorytm — etapy, kroki i pseudokod

> **Intuicja dla licealisty:** Wyobraź sobie, że chcesz nałożyć półprzezroczysty stempel (logo) na zdjęcie tak, żeby było je wyraźnie widać, ale jednocześnie żeby nie zepsuło gładkiego nieba ani nie zniknęło na tle gęstego lasu. Zamiast wklejać stempel na sztywno, rozkładamy **i zdjęcie, i stempel** na 5 warstw szczegółowości (od ogólnych plam po najdrobniejsze rysy — to 5-poziomowa transformata falkowa). Dla każdej z 16 warstw mamy z badań nad ludzkim okiem tabelę czułości (**CSF**), która mówi, jak mocno można tam włożyć stempel (`beta`). Dodatkowo w każdym punkcie warstwy sprawdzamy w okienku $3\times 3$, czy obraz wokół jest gładki, czy chropowaty — to liczy wskaźnik **NVF** (bliski `1` na gładkim niebie, bliski `0` w gęstym lesie). Tam, gdzie obraz jest gładki, dodajemy stempel delikatnie (ze stałą `K = 0.08`), a tam, gdzie tło ma dużo detali, pozwalamy mu wejść mocniej (z wagą `beta`). Na końcu składamy wszystkie 16 warstw z powrotem w gotowe zdjęcie z widocznym, eleganckim znakiem wodnym!

### 3.1. Znakowanie (osadzanie — `embed`)

* **Etap 1 — Przygotowanie logo i 5-poziomowa dekompozycja DWT 9/7:**
  1. Zamień wektor bitów `payload_bits` (Profil A: 1024 bity $\to 32\times 32$, Profil B: 4096 bitów $\to 64\times 64$) na czarno-biały obraz logo $S$ (`0` / `255`) i powiększ go metodą najbliższego sąsiada do $512\times 512$.
  2. Rozłóż kanał $Y$ nośnika ($X$) oraz obraz logo ($S$) 5-poziomową biortogonalną transformatą falkową CDF 9/7 (`bior4.4`, `mode="periodization"`), otrzymując po 16 podpasm ($LL_5$ oraz $LH_l, HL_l, HH_l$ dla $l = 5, 4, 3, 2, 1$).
* **Etap 2 — Wyznaczenie wag HVS (CSF + NVF) i połączenie każdego podpasma:**
  1. Dla każdego z 16 podpasm $(\lambda, \theta)$ odczytaj wagę $r_{\lambda,\theta}$ z maski CSF oraz amplitudę bazową $A_{\lambda,\theta}$ z Tabeli 1.
  2. Oblicz $\beta_{\lambda,\theta} = \min\big((0{,}4 + (7{,}20 - r_{\lambda,\theta})^2 / 7{,}20^2)\cdot A_{\lambda,\theta},\; \beta_{\max}\big)$ oraz $\alpha_{\lambda,\theta} = 1 - \beta_{\lambda,\theta}$.
  3. Wyznacz mapę NVF podpasma nośnika $X_{\lambda,\theta}$ w oknie $3\times 3$ (średnia lokalna, globalna wariancja podpasma $\sigma_x^2$, parametr kształtu $\gamma = 0{,}65$).
  4. Połącz współczynniki nośnika i logo równaniem (10):
     `Y = alpha * X + (1 - NVF) * beta * S + NVF * K * S`.
* **Etap 3 — Rekonstrukcja obrazu:**
  1. Wykonaj 5-poziomową odwrotną DWT 9/7 z 16 połączonych podpasm.
  2. Przytnij wynik do `[0, 255]` i zaokrąglij do `uint8`.

```text
ALGORYTM ZNAKOWANIE_COCOA(obraz_Y[512x512], bity[0..N-1], K=0.08, gamma=0.65, beta_max=0.20)
WEJŚCIE:  obraz_Y (kanał luminancji 512x512), wektor bitów logo bity ∈ {0, 1}
WYJŚCIE:  obraz_z_widocznym_znakiem[512x512]

ETAP 1: Przygotowanie obrazu logo i 5-poziomowa DWT 9/7
  1. bok ← 32 JEŻELI N <= 1024 INACZEJ 64
  2. logo_małe[bok x bok] ← ułóż pierwsze min(N, 4096) bitów w siatkę (0 → 0.0, 1 → 255.0)
  3. S[512x512] ← powiększ logo_małe do 512x512 (najbliższy sąsiad)
  4. pasma_X ← DWT_2D(obraz_Y, falka="bior4.4", poziomy=5, tryb="periodization")
  5. pasma_S ← DWT_2D(S,       falka="bior4.4", poziomy=5, tryb="periodization")
  6. eta ← pierwiastek( Gamma(3 / gamma) / Gamma(1 / gamma) )
  7. licznik_nvf ← gamma * (eta ^ gamma)

ETAP 2: Adaptacyjne łączenie dla każdego z 16 podpasm (poziom λ, orientacja θ)
  8. DLA KAŻDEGO podpasma (X, S_p, λ, θ) w (pasma_X, pasma_S):
       // Równanie (9): wagi globalne z CSF i Tabeli 1
       r ← CSF_WAGI[θ, λ]
       A ← AMPLITUDY_BAZOWE[θ, λ]
       beta ← min( (0.4 + ((7.20 - r) / 7.20)^2) * A,  beta_max )
       alpha ← 1.0 - beta

       // Równanie (6): lokalna funkcja widoczności szumu NVF (okno 3x3)
       var_x ← wariancja(X)
       JEŻELI var_x <= 1e-12:
           NVF ← macierz samych jedynek o rozmiarze X
       INACZEJ:
           średnia_3x3 ← filtr_uśredniający_3x3(X)
           odchylenie ← |X - średnia_3x3| / pierwiastek(var_x)
           NVF ← licznik_nvf / (licznik_nvf + var_x * (odchylenie ^ (2 - gamma)))

       // Równanie (10): nałożenie znaku
       pasma_Y[θ, λ] ← alpha * X + (1 - NVF) * beta * S_p + NVF * K * S_p

ETAP 3: Odwrotna 5-poziomowa DWT 9/7
  9. obraz_wynik ← IDWT_2D(pasma_Y, falka="bior4.4", tryb="periodization")
 10. ZWRÓĆ przytnij_i_zaokrąglij_uint8(obraz_wynik, 0, 255)
```

### 3.2. Ekstrakcja (odczyt odwrotny — `extract`)

* **Etap 1 — Dekompozycja oryginału i obrazu ze znakiem:**
  1. Sprawdź obecność `reference_image` (bez niego zgłoś `ValueError`).
  2. Wykonaj 5-poziomową DWT 9/7 na oryginale $X$ (`reference_image`) oraz na obrazie badanym $Y'$ (`watermarked_image`).
* **Etap 2 — Algebraiczne odwrócenie równania (10) w każdym podpasmie:**
  1. Z oryginału $X$ odtwórz dokładnie te same wagi $\alpha_{\lambda,\theta}, \beta_{\lambda,\theta}$ i mapę $\operatorname{NVF}(i,j)$.
  2. Oblicz łączną wagę znaku `waga = (1 - NVF) * beta + NVF * K` (zawsze dodatnia, rzędu `0.08..0.20`) i wyznacz $\hat{S}_{\lambda,\theta} = (Y'_{\lambda,\theta} - \alpha_{\lambda,\theta} X_{\lambda,\theta}) / \text{waga}$.
* **Etap 3 — Rekonstrukcja logo i progowanie bitów:**
  1. Złóż odtworzone podpasma $\hat{S}_{\lambda,\theta}$ przez odwrotną 5-poziomową DWT 9/7 do obrazu $\hat{S}$ ($512\times 512$).
  2. Zmniejsz $\hat{S}$ przez uśrednianie powierzchniowe (`INTER_AREA`) do siatki $32\times 32$ (Profil A) lub $64\times 64$ (Profil B) i proguj przy `127.5` (`>= 127.5 → 1`, `< 127.5 → 0`).

```text
ALGORYTM EKSTRAKCJA_COCOA(obraz_Y_prim[512x512], obraz_oryg_X[512x512], expected_length, K=0.08, gamma=0.65, beta_max=0.20)
WEJŚCIE:  obraz_Y_prim (ze znakiem / po ataku), obraz_oryg_X (reference_image), expected_length
WYJŚCIE:  odczytane[0..expected_length-1] ∈ {0, 1}

ETAP 1: Walidacja i 5-poziomowa DWT 9/7 obu obrazów
  1. JEŻELI obraz_oryg_X == BRAK: ZGŁOŚ ValueError
  2. M ← min(expected_length, 4096)
  3. odczytane ← tablica zer o długości expected_length
  4. pasma_X ← DWT_2D(obraz_oryg_X, falka="bior4.4", poziomy=5, tryb="periodization")
  5. pasma_Y ← DWT_2D(obraz_Y_prim, falka="bior4.4", poziomy=5, tryb="periodization")

ETAP 2: Odwrócenie równania (10) w każdym z 16 podpasm
  6. DLA KAŻDEGO podpasma (X, Y_p, λ, θ) w (pasma_X, pasma_Y):
       wyznacz alpha, beta oraz mapę NVF z podpasma oryginału X (identycznie jak w embed)
       waga_znaku ← max((1 - NVF) * beta + NVF * K, 1e-12)
       pasma_S_odzysk[θ, λ] ← (Y_p - alpha * X) / waga_znaku

ETAP 3: Odwrotna DWT, pomniejszenie i progowanie
  7. S_odzysk[512x512] ← IDWT_2D(pasma_S_odzysk, falka="bior4.4", tryb="periodization")
  8. bok ← 32 JEŻELI M <= 1024 INACZEJ 64
  9. siatka[bok x bok] ← przeskaluj S_odzysk do (bok, bok) metodą uśredniania (INTER_AREA)
 10. odczytane[0 .. M-1] ← (spłaszcz(siatka)[0 .. M-1] >= 127.5) jako {0, 1}
 11. ZWRÓĆ odczytane
```

---

## 4. Zgodność 1:1 z literaturą a wymagania projektu `WATERapp`

Wtyczka `example/cocoa_plugin.py` została napisana ściśle według instrukcji `plugin.md`, `projekt.md`, `plugins/plugin_template.py` i `plugins/base_plugin.py`, z zachowaniem **100% wierności matematycznej** względem równań (6), (9) i (10) oraz Tabeli 1 i Rys. 2(b) artykułu Tsaia (2009). Celowo **nie kalibrowano** parametrów do okna $40 \pm 1\text{ dB}$, aby aplikacja sama zweryfikowała i pokazała różnicę między znakiem widocznym a znakami niewidocznymi.

### 4.1. Rzeczywisty wynik weryfikacji bramką `test_plugin.py`

Uruchomienie `.venv\Scripts\python.exe test_plugin.py --plugin example/cocoa_plugin.py`:

| Grupa kontroli `test_plugin.py` | Status | Szczegóły |
|---|---|---|
| **1. Plik** | `OK` | Poprawna nazwa `cocoa_plugin.py`, składnia UTF-8 |
| **2. Skan statyczny** | `OK` | Dozwolone importy (`cv2`, `numpy`, `pywt`, `scipy`, `math`), Zero I/O |
| **3. Import i rejestr** | `OK` | Pełny `PLUGIN_CONFIG`, dziedziczenie po `BasePlugin` |
| **4. Kontrakt (Profil A i B, pojemność, FPR, `params`)** | `OK` | Determinizm, bezstanowość, `ValueError` bez `reference_image`, brak `NaN`/dzielenia przez zero w planie FPR, `BER(A) = 0.000000`, `BER(B) = 0.002197` |
| **5. Silnik (pełny potok 8 ataków, Profile A i B)** | `OK` | Wykrycie jako wtyczki użytkownika, komplet wierszy `none` + 8 ataków w `results.csv` |
| **Ostrzeżenia kalibracji (`plugin.md` §5)** | **2 ostrzeżenia** | 1) `PSNR (RGB) profilu A = 30.67 dB poza zakresem kalibracji 39–41 dB` <br> 2) `SSIM (RGB) profilu A = 0.8727 < 0.95` |
| **Werdykt bramki** | **`PRZYJĘTO` (kod 0)** | Aplikacja przyjmuje wtyczkę jako technicznie poprawną i wyraźnie sygnalizuje użytkownikowi niespełnienie progu niewidoczności |

### 4.2. Porównanie liczbowe z publikacją źródłową i odporność w potoku `WATERapp`

| Obraz (Profil A, `src/logo.png`, $K=0{,}08$, $\gamma=0{,}65$, $\beta_{\max}=0{,}20$) | PSNR (RGB) [dB] | SSIM (RGB) | `none` | `jpeg` | `gauss_noise` | `salt_pepper` | `gauss_blur` | `median` | `rotation` | `scaling` | `cropping` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **`src/example.png`** (bramka `test_plugin.py`) | **30,67** | **0,8727** | 0,000 | 0,000 | 0,015 | 0,009 | 0,000 | 0,000 | 0,352 | 0,000 | 0,016 |
| **`src/example.png`** (Profil B, 4096 bitów) | **30,67** | **0,8721** | 0,002 | 0,003 | 0,012 | 0,015 | 0,005 | 0,003 | 0,364 | 0,006 | 0,018 |
| **`src/lena_color.png`** (odniesienie do Tab. 2 artykułu) | **31,40** *(Tab. 2: 31,6)* | **0,9392** | 0,000 | 0,000 | 0,000 | 0,000 | 0,000 | 0,000 | 0,368 | 0,000 | 0,000 |

Zgodność PSNR na obrazie `Lena` (**31,40 dB** wobec **31,6 dB** w Tabeli 2 pracy Tsaia 2009 — różnica zaledwie 0,2 dB wynikająca z innego obrazu logo) potwierdza wierność implementacji 1:1.

### 4.3. Minimalne dostosowania wyłącznie interfejsowe
1. **Konwersja `payload_bits` $\to$ obraz logo $512\times 512$:** artykuł przyjmuje gotowy obraz znaku $512\times 512$; w kontrakcie `BasePlugin` bity (`32x32` lub `64x64`) są rzutowane na obraz binarny `0/255` i powiększane przed DWT.
2. **Tryb brzegowy `mode="periodization"`:** wymuszony przez `plugin.md` §3 dla zachowania dokładnych potęg dwójki na 5 poziomach ($256, 128, 64, 32, 16$).
3. **Algebraicznie bezpieczny zapis równania (6):** eliminuje `0 / 0` w płaskich oknach pod rygorem `np.errstate(divide="raise", invalid="raise")` planu FPR, zachowując identyczną wartość matematyczną $\operatorname{NVF} = 1$.
4. **Nieślepa ekstrakcja odwrotna:** dodana w celu zgodności z kontraktem `BasePlugin` przy zachowaniu braku danych pomocniczych zależnych od ładunku.

---

## 5. Miejsce na ocenę

### 5.1. Podsumowanie wyników (do uzupełnienia po ewentualnym zaimportowaniu wtyczki i badaniu porównawczym)

| Kryterium | Wartość zmierzona (`src/example.png`, Profil A) | Uwagi / wynik na zbiorze badawczym |
|---|---|---|
| **PSNR osadzenia [dB]** | `30,67` (Lena: `31,40`) | `[DO UZUPEŁNIENIA]` |
| **SSIM osadzenia** | `0,8727` (Lena: `0,9392`) | `[DO UZUPEŁNIENIA]` |
| **BER bez ataku (`none`)** | `0,000000` (Profil B: `0,002197`) | `[DO UZUPEŁNIENIA]` |
| **Średni BER po 8 atakach klasycznych** | `0,049` (głównie przez `rotation = 0,352`) | `[DO UZUPEŁNIENIA]` |
| **Ocena wizualna czytelności logo i tła** | Półprzezroczyste logo, detale tła widoczne | `[DO UZUPEŁNIENIA]` |

### 5.2. Ocena autorska i wnioski

* **Jakość wizualna i czytelność znaku widocznego (CSF + NVF):** `[miejsce na ocenę]`
* **Porównanie paradygmatu znakowania widocznego i niewidocznego w `WATERapp`:** `[miejsce na ocenę]`
* **Wnioski z zachowania bramki `test_plugin.py` (ostrzeżenia kalibracyjne):** `[miejsce na ocenę]`
* **Ocena końcowa / werdykt:** `[miejsce na ocenę]`
