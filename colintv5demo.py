# -*- coding: utf-8 -*-
# N–M Etkileşim Diyagramı v2.1.1 (masaüstü)
# Copyright (c) 2026 Tolga Yılmaz. Tüm hakları saklıdır. / All rights reserved.
# Yazılı izin olmadan kopyalanamaz, değiştirilemez, yeniden yayımlanamaz. Bkz. LICENSE.

COMPACT_UI = True  # sol panel ve donatı bölümü daha kompakt

import re
import numpy as np
import tkinter as tk
from tkinter import ttk, messagebox, filedialog

import matplotlib
matplotlib.use("TkAgg")
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.figure import Figure
from matplotlib.patches import Circle, Rectangle

import pandas as pd  # Excel okuma için

# (İsteğe bağlı) fontların sembolleri düzgün göstermesi için:
try:
    import tkinter.font as tkfont
    tkfont.nametofont("TkDefaultFont").configure(family="Segoe UI")
except Exception:
    pass
from matplotlib import rcParams
rcParams["font.family"] = "DejaVu Sans"


# ======================================================
# 1. Yardımcı Hesap Fonksiyonları
# ======================================================
def compute_k1(fck):
    """TS500: k1 = 0.85 (fck <= 25), 0.85 - 0.006 (fck - 25) >= 0.70."""
    if fck <= 25:
        return 0.85
    return max(0.70, round(0.85 - 0.006 * (fck - 25), 3))


EPS_CU = 0.003   # TS500: eğilmede beton ezilme birim kısalması
EPS_C0 = 0.002   # saf eksenel basınçta beton birim kısalması


def steel_strain(d, c, h):
    """Basınç yüzünden d derinliğindeki birim deformasyon (basınç +).
    c <= h : basınç yüzünde εcu = 0.003.
    c >  h : doğru, basınç yüzünden h/3 derinlikteki noktada ε = 0.002 sabit kalacak şekilde
             döner (pivot). c = h'de yüzde 0.003, c → ∞'da her yerde 0.002 verir; arada süreklidir."""
    if c <= h:
        return EPS_CU * (c - d) / c
    return EPS_C0 * (c - d) / (c - h / 3.0)


def _plate(As_arr, d_arr, b, h):
    """Donatı katmanı, kesit genişliğinde t = As/b kalınlığında eşdeğer şerit kabul edilir.
    Beton bloğu bu şeridi geçerken yer değiştiren beton sürekli düşülür (sıçrama olmaz).
    Aynı seviyedeki satırlar tek şerittir: kalınlık toplam alandan bulunur, yoksa beton iki kez düşülür."""
    level = (d_arr[:, None] == d_arr[None, :]) @ As_arr      # aynı seviyedeki toplam alan
    t = np.maximum(level / b, 1e-9)
    lo = np.clip(d_arr - t / 2.0, 0.0, np.maximum(h - t, 0.0))
    return t, lo


def NMforC(cdh, h, b, fcd, fyd, E, As_arr, xi_arr, k1, k3):
    """Basınç yüzü +h/2 tarafında, tarafsız eksen derinliği c = cdh·h için (N [kN], M [kN·m])."""
    As_arr = np.asarray(As_arr, float)
    xi_arr = np.asarray(xi_arr, float)
    c = max(cdh * h, 1e-6 * h)
    a = min(k1 * c, h)
    d_arr = h / 2.0 - xi_arr

    sig = np.clip(E * steel_strain(d_arr, c, h), -fyd, fyd)
    t, lo = _plate(As_arr, d_arr, b, h)
    frac = np.clip((a - lo) / t, 0.0, 1.0)              # katmanın blok içinde kalan oranı
    Fs = As_arr * (sig - k3 * fcd * frac) / 1000.0      # kN (yer değiştiren beton düşülmüş)

    Fc = k3 * fcd * a * b / 1000.0                      # kN
    N = Fc + Fs.sum()
    M = Fc * (h / 2.0 - a / 2.0) / 1000.0 + (Fs * xi_arr).sum() / 1000.0
    return N, M


def _branch(h, b, fcd, fyd, E, As_arr, xi_arr, k1, k3):
    """Basınç yüzü +h/2 olan yarım eğri: saf basınçtan saf çekmeye. Satırlar: N, M, c."""
    z = 385
    cdh_int = np.geomspace(1000.0, 1.2, 200)            # c > h bölgesi (sık)
    arr = np.delete(np.geomspace(1.2, 1.2 * 0.99 ** (z - 1), num=z), 0)

    # Kırılma noktaları örneklenmezse doğru parçası kırılmayı keser ve M fazla çıkar.
    d_arr = h / 2.0 - xi_arr
    ey = fyd / E
    r = ey / EPS_C0
    t, lo = _plate(As_arr, d_arr, b, h)
    brk = [1.0 / k1]                                    # blok kesiti doldurur
    brk += list(lo / k1 / h) + list((lo + t) / k1 / h)  # blok donatı şeridine girer / geçer
    for di in d_arr:
        if ey < EPS_CU:                                 # c <= h, basınçta akma
            brk.append(EPS_CU * di / (EPS_CU - ey) / h)
        brk.append(EPS_CU * di / (EPS_CU + ey) / h)     # c <= h, çekmede akma
        if abs(1.0 - r) > 1e-12:                        # c > h, basınçta akma (pivot)
            brk.append((di - r * h / 3.0) / (1.0 - r) / h)
    brk = [x for x in brk if arr.min() < x < 1000.0]
    c_h = np.unique(np.concatenate((cdh_int, arr, brk)))[::-1]

    out = np.zeros((len(c_h), 3))
    for i, ch in enumerate(c_h):
        out[i, :2] = NMforC(ch, h, b, fcd, fyd, E, As_arr, xi_arr, k1, k3)
        out[i, 2] = ch * h
    # Saf çekme: tüm donatı akar, c tanımsız
    out[-1] = [-As_arr.sum() * fyd / 1000.0, -(As_arr * xi_arr).sum() * fyd / 1e6, np.nan]
    return out


def build_curve(params):
    """Kapalı N–M diyagramı. NMC sütunları: N, M, c (mm), basınç yüzü (+1: +h/2, -1: -h/2)."""
    b, h, fck, fyk, gC, gS, E, k3 = (params[k] for k in ["b", "h", "fck", "fyk", "gC", "gS", "E", "k3"])
    As_arr = np.array(params["As"], float)
    xi_arr = np.array(params["xi"], float)

    fcd = fck / gC
    fyd = fyk / gS
    k1 = compute_k1(fck)

    pos = _branch(h, b, fcd, fyd, E, As_arr, xi_arr, k1, k3)
    neg = _branch(h, b, fcd, fyd, E, As_arr, -xi_arr, k1, k3)   # kesit ters çevrilir
    neg[:, 1] *= -1.0
    pos = np.column_stack((pos, np.ones(len(pos))))
    neg = np.column_stack((neg, -np.ones(len(neg))))
    # +yüz: saf basınç → saf çekme, sonra −yüz: saf çekme → saf basınç, ilk noktaya kapan
    NMC = np.vstack((pos, neg[-2::-1], pos[:1]))

    Nmax_TS500 = 0.9 * fcd * b * h / 1000.0      # TS500: Nd ≤ 0.9 fcd Ac
    Nmax_TBDY = 0.4 * fck * b * h / 1000.0       # TBDY 2018: Ndm ≤ 0.40 fck Ac
    e_min = 15.0 + 0.03 * h
    return {"NMC": NMC, "Nmax_TS500": Nmax_TS500, "Nmax_TBDY": Nmax_TBDY, "e_min": e_min, "k1": k1,
            "fcd": fcd, "fyd": fyd}


def _interp_c(c1, c2, t):
    # Saf çekme noktasında c tanımsız (NaN) -> sonuç c de NaN, ama M/N yine bulunur
    if np.isfinite(c1) and np.isfinite(c2):
        return c1 + t * (c2 - c1)
    return np.nan


def _dedupe(points, tol=1e-6):
    # Hedef değer bir köşe noktasına denk gelirse aynı çözüm iki kez bulunur
    out = []
    for p in points:
        if not any(abs(p[0] - q[0]) <= tol and abs(p[1] - q[1]) <= tol for q in out):
            out.append(p)
    return out


def interp_M_given_N_with_c(N0, M_arr, N_arr, c_arr, s_arr=None):
    """N = N0 doğrusunun eğriyi kestiği noktalar: [(M, N, c, yüz), ...]"""
    s_arr = np.ones(len(N_arr)) if s_arr is None else s_arr
    out = []
    for i in range(len(N_arr) - 1):
        N1, N2 = N_arr[i], N_arr[i + 1]
        if (N1 - N0) * (N2 - N0) <= 0 and N1 != N2:
            t = (N0 - N1) / (N2 - N1)
            if 0 <= t <= 1:
                M = M_arr[i] + t * (M_arr[i + 1] - M_arr[i])
                out.append((M, N0, _interp_c(c_arr[i], c_arr[i + 1], t), s_arr[i]))
    return _dedupe(out)


def interp_N_given_M_with_c(M0, M_arr, N_arr, c_arr, s_arr=None):
    """M = M0 doğrusunun eğriyi kestiği noktalar: [(M, N, c, yüz), ...]"""
    s_arr = np.ones(len(M_arr)) if s_arr is None else s_arr
    out = []
    for i in range(len(M_arr) - 1):
        M1, M2 = M_arr[i], M_arr[i + 1]
        if (M1 - M0) * (M2 - M0) <= 0 and M1 != M2:
            t = (M0 - M1) / (M2 - M1)
            if 0 <= t <= 1:
                N = N_arr[i] + t * (N_arr[i + 1] - N_arr[i])
                out.append((M0, N, _interp_c(c_arr[i], c_arr[i + 1], t), s_arr[i]))
    return _dedupe(out)


def _fmt_c(c, side=1):
    if not np.isfinite(c):
        return "— (saf çekme)"
    return f"{c:.1f} mm ({'+' if side > 0 else '−'}h/2 yüzünden)"


def bar_area(n, phi):
    """n adet φ çaplı çubuğun alanı (mm²)."""
    return n * np.pi * phi * phi / 4.0


def section_state(c, side, params, res):
    """Verilen tarafsız eksende kesitin iç durumu. c = NaN saf çekmedir.
    d basınç yüzünden ölçülür. N ve M eğriyle aynı fonksiyondan (NMforC) gelir."""
    b, h, E, k3 = (params[k] for k in ["b", "h", "E", "k3"])
    fcd, fyd, k1 = res["fcd"], res["fyd"], res["k1"]
    As, x = np.array(params["As"], float), np.array(params["xi"], float)
    d = h / 2.0 - side * x
    if not np.isfinite(c):
        F = -As * fyd / 1000.0
        return {"c": c, "side": side, "a": 0.0, "Fc": 0.0, "d": d, "eps": np.full(len(As), np.nan),
                "sig": np.full(len(As), -fyd), "F": F, "N": F.sum(), "M": (F * x).sum() / 1000.0}
    a = min(k1 * c, h)
    eps = steel_strain(d, c, h)
    sig = np.clip(E * eps, -fyd, fyd)
    t, lo = _plate(As, d, b, h)
    F = As * (sig - k3 * fcd * np.clip((a - lo) / t, 0.0, 1.0)) / 1000.0
    N, M = NMforC(c / h, h, b, fcd, fyd, E, As, side * x, k1, k3)
    return {"c": c, "side": side, "a": a, "Fc": k3 * fcd * a * b / 1000.0, "d": d, "eps": eps,
            "sig": sig, "F": F, "N": N, "M": side * M}


def failure_text(st, params, res):
    if not np.isfinite(st["c"]):
        return "Saf çekme: beton çatlak, bütün donatı akmış"
    if st["c"] > params["h"]:
        return "Kesitin tamamı basınçta"
    ey = res["fyd"] / params["E"]
    used = np.array(params["As"], float) > 0
    far = st["eps"][used][np.argmax(st["d"][used])]
    if abs(far + ey) < 0.01 * ey:
        return "Dengeli kırılma: beton ezilirken çekme donatısı akar"
    if far < -ey:
        return "Çekme kırılması: çekme donatısı akmış"
    return "Basınç kırılması: çekme donatısı akmadan beton ezilir"


def nearest_on_curve(px, py, X, Y):
    """(px, py) noktasına en yakın eğri noktası: (i, t), i. doğru parçası üzerinde t oranı."""
    dx, dy = np.diff(X), np.diff(Y)
    q = dx * dx + dy * dy
    t = np.clip(((px - X[:-1]) * dx + (py - Y[:-1]) * dy) / np.where(q > 0, q, 1.0), 0.0, 1.0)
    e = (px - X[:-1] - t * dx) ** 2 + (py - Y[:-1] - t * dy) ** 2
    i = int(np.argmin(e))
    return i, float(t[i])


def bar_layout(rows, b, h):
    """rows: [(satır no, adet, çap, x)]. Aynı x'teki satırlar tek sırada birleşir, kalın çubuklar
    köşelere gelir. Dönüş: ([(satır no, çap, x, y)], sığmayan x'ler); y genişlik yönünde, merkezden."""
    rows = [r for r in rows if r[1] > 0 and r[2] > 0 and abs(r[3]) <= h / 2]
    if not rows:
        return [], []
    edge = min(h / 2 - abs(r[3]) for r in rows)         # yan pas payı, üst/alt pas payına eşit alınır
    if edge > b / 4:
        edge = min(40.0, b / 4)
    edge = max(edge, max(r[2] for r in rows) / 2)
    groups = {}
    for i, n, phi, x in rows:
        groups.setdefault(x, []).extend([(phi, i)] * min(int(n), 200))
    bars, tight = [], []
    for x, lst in groups.items():
        lst.sort(key=lambda v: -v[0])
        m = len(lst)
        row = [None] * m
        for k, bar in enumerate(lst):
            row[m - 1 - k // 2 if k % 2 else k // 2] = bar
        gap = (b - 2 * edge) / (m - 1) if m > 1 else 0.0
        for k, (phi, i) in enumerate(row):
            bars.append((i, phi, x, -b / 2 + edge + k * gap if m > 1 else 0.0))
        if any(gap < (row[k][0] + row[k - 1][0]) / 2 for k in range(1, m)):
            tight.append(x)
    return bars, tight


# ======================================================
# 2. Excel'den Donatı Oku (başlıksız dosya: header=None)
# ======================================================
def _parse_float_any(v):
    """1592, '1 592', '1592 mm2', 'As=1592' -> 1592.0"""
    if v is None or (isinstance(v, float) and pd.isna(v)):
        return None
    s = str(v).strip()
    if not s:
        return None
    s = s.replace("\u00a0", "").replace(" ", "").replace(",", ".")
    m = re.search(r"[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?", s)
    if not m:
        return None
    try:
        return float(m.group(0))
    except ValueError:
        return None


def read_rebar_from_excel(path, max_rows=50):
    """
    A sütunu -> adet, B sütunu -> çap φ (mm), C sütunu -> x (mm).
    Sayı içermeyen satırlar (ör. başlık) atlanır.
    """
    df = pd.read_excel(path, sheet_name=0, dtype=object, header=None)

    if df.shape[1] < 3:
        raise ValueError("Excel'de en az üç sütun olmalı: adet, çap φ (mm), x (mm).")

    rows, skipped = [], 0
    for raw in df.iloc[:, :3].values:
        vals = [_parse_float_any(v) for v in raw]
        if any(v is None for v in vals):
            skipped += 1
            continue
        rows.append(vals)
        if len(rows) >= max_rows:
            break

    if not rows:
        raise ValueError("Excel'den geçerli adet–çap–x satırı okunamadı (format/boş hücre olabilir).")
    return rows, skipped


# ======================================================
# 3. GUI
# ======================================================
DEFAULT_ROWS = [("3", "26", "-215"), ("2", "26", "0"), ("3", "26", "215")]   # adet, çap, x
C_COMP, C_TENS = "#2563eb", "#dc3545"                                         # basınç, çekme


class NMApp(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title("N–M Etkileşim Diyagramı v2.1.1 (TS500 / TBDY) · © 2026 Tolga Yılmaz")
        self.geometry("1240x860")
        self.minsize(1100, 700)

        self._build_vars()
        self._build_layout()
        self._build_donati_slots()
        self._draw()

        try:
            self.state("zoomed")  # Windows; Linux/macOS'ta desteklenmeyebilir
        except tk.TclError:
            pass

    def _build_vars(self):
        self.b_var = tk.DoubleVar(value=300.0)
        self.h_var = tk.DoubleVar(value=500.0)
        self.fck_var = tk.DoubleVar(value=30.0)
        self.fyk_var = tk.DoubleVar(value=420.0)
        self.gC_var = tk.DoubleVar(value=1.5)
        self.gS_var = tk.DoubleVar(value=1.15)
        self.E_var = tk.DoubleVar(value=200000.0)
        self.k3_var = tk.DoubleVar(value=0.85)

        self.n_var = tk.IntVar(value=3)

        self.show_TS = tk.BooleanVar(value=True)
        self.show_TB = tk.BooleanVar(value=True)
        self.show_em = tk.BooleanVar(value=True)

        self.N_target_var = tk.StringVar(value="")
        self.M_target_var = tk.StringVar(value="")
        self.N2M_res_var = tk.StringVar(value="—")
        self.M2N_res_var = tk.StringVar(value="—")

        self.row_entries = []      # her satır: (adet, çap, x) giriş kutuları
        self.last = None           # son geçerli hesap: (params, res)
        self.state_c = None        # seçili nokta: (c, yüz)
        self.pinned = False        # grafiğe tıklanınca seçim sabitlenir

    def _build_layout(self):
        left = ttk.Frame(self, padding=(6 if COMPACT_UI else 8))
        left.pack(side=tk.LEFT, fill=tk.Y)

        bf = ttk.Frame(left)
        bf.pack(side=tk.BOTTOM, fill=tk.X, pady=(4, 0))   # önce yerleşir: alçak ekranda düğmeler kaybolmaz
        ttk.Button(bf, text="Hesapla & Çiz", command=self._draw).pack(side=tk.LEFT, padx=4)
        ttk.Button(bf, text="CSV Dışa Aktar", command=self._export_csv).pack(side=tk.LEFT, padx=4)
        ttk.Button(bf, text="Reset", command=self._reset_defaults).pack(side=tk.LEFT, padx=4)

        ttk.Label(left, text="N–M Etkileşim Diyagramı v2.1.1", font=("Segoe UI", 11, "bold")).pack(anchor="w")
        ttk.Label(left, text="Geliştiren: Tolga Yılmaz · © 2026, tüm hakları saklıdır").pack(anchor="w", pady=(0, 4))

        # Genel Girdiler
        gf = ttk.LabelFrame(left, text="Genel Girdiler")
        gf.pack(fill=tk.X, pady=(0, 6 if COMPACT_UI else 8))

        for i, (lbl, var) in enumerate([
            ("b (mm)", self.b_var), ("h (mm)", self.h_var),
            ("fck (MPa)", self.fck_var), ("fyk (MPa)", self.fyk_var),
            ("γc", self.gC_var), ("γs", self.gS_var),
            ("E (MPa)", self.E_var), ("k3 (β)", self.k3_var)
        ]):
            r, col = divmod(i, 2)
            ttk.Label(gf, text=lbl, width=10).grid(row=r, column=2 * col, padx=(6, 0), pady=1, sticky="w")
            e = ttk.Entry(gf, textvariable=var, width=9)
            e.grid(row=r, column=2 * col + 1, padx=(0, 6), pady=1)
            e.bind("<KeyRelease>", lambda _e: self._draw_rebar_preview())

        # Donatı sayısı + Excel
        nf = ttk.LabelFrame(left, text="Donatı Sırası")
        nf.pack(fill=tk.X, pady=(0, 6 if COMPACT_UI else 8))

        r = ttk.Frame(nf)
        r.pack(fill=tk.X, padx=6, pady=(1 if COMPACT_UI else 2))
        ttk.Label(r, text="Sıra sayısı", width=16).pack(side=tk.LEFT)
        sp = ttk.Spinbox(
            r, from_=1, to=50, textvariable=self.n_var, width=10,
            command=self._build_donati_slots
        )
        sp.pack(side=tk.LEFT)
        sp.bind("<Return>", lambda e: self._build_donati_slots())

        r2 = ttk.Frame(nf)
        r2.pack(fill=tk.X, padx=6, pady=(3 if COMPACT_UI else 4))
        ttk.Button(r2, text="Slotları Yenile", command=self._build_donati_slots).pack(side=tk.LEFT, padx=(0, 6))
        ttk.Button(r2, text="Excel'den Oku (adet, φ, x)", command=self._load_rebar_from_excel).pack(side=tk.LEFT)

        # Scrollable donatı
        self.donati_container = ttk.LabelFrame(left, text="Donatı Katmanları (adet, çap, konum)")
        self.donati_container.pack(fill=tk.BOTH, expand=False, pady=(0, 6 if COMPACT_UI else 8))

        self.donati_canvas = tk.Canvas(self.donati_container, height=(120 if COMPACT_UI else 200))
        self.donati_scroll = ttk.Scrollbar(self.donati_container, orient="vertical", command=self.donati_canvas.yview)
        self.donati_inner = ttk.Frame(self.donati_canvas)

        self.donati_inner.bind("<Configure>", lambda e: self.donati_canvas.configure(
            scrollregion=self.donati_canvas.bbox("all")
        ))
        self.donati_canvas.create_window((0, 0), window=self.donati_inner, anchor="nw")
        self.donati_canvas.configure(yscrollcommand=self.donati_scroll.set)

        self.donati_canvas.pack(side=tk.LEFT, fill=tk.BOTH, expand=True)
        self.donati_scroll.pack(side=tk.RIGHT, fill=tk.Y)

        def _on_mousewheel(event):
            if event.delta:
                delta = -1 * (event.delta // 120)
            else:
                delta = 1 if getattr(event, "num", None) == 5 else -1
            self.donati_canvas.yview_scroll(delta, "units")

        # Tekerlek yalnızca imleç donatı listesinin üzerindeyken kaydırsın
        def _bind_wheel(_e):
            for seq in ("<MouseWheel>", "<Button-4>", "<Button-5>"):
                self.donati_canvas.bind_all(seq, _on_mousewheel)

        def _unbind_wheel(_e):
            for seq in ("<MouseWheel>", "<Button-4>", "<Button-5>"):
                self.donati_canvas.unbind_all(seq)

        self.donati_container.bind("<Enter>", _bind_wheel)
        self.donati_container.bind("<Leave>", _unbind_wheel)

        # Girilen donatının ölçekli çizimi (yazdıkça güncellenir)
        pf = ttk.LabelFrame(left, text="Donatı Yerleşimi")
        pf.pack(fill=tk.X, pady=(0, 6 if COMPACT_UI else 8))
        self.preview = tk.Canvas(pf, height=165, width=300, bg="white", highlightthickness=0)
        self.preview.pack(fill=tk.X, padx=6, pady=(2, 0))
        self.preview.bind("<Configure>", lambda e: self._draw_rebar_preview())
        self.preview_note = ttk.Label(pf, text="", font=("Segoe UI", 8))
        self.preview_note.pack(anchor="w", padx=6, pady=(0, 2))

        # Sorgular
        qf = ttk.LabelFrame(left, text="Sorgu (Interpolasyon)")
        qf.pack(fill=tk.X, pady=(0, 6 if COMPACT_UI else 8))

        def add_pair(label_in, var_in, label_out, var_out):
            r1 = ttk.Frame(qf)
            r1.pack(fill=tk.X, padx=6, pady=(1 if COMPACT_UI else 2))
            ttk.Label(r1, text=label_in, width=16).pack(side=tk.LEFT)
            ttk.Entry(r1, textvariable=var_in, width=12).pack(side=tk.LEFT)

            r2 = ttk.Frame(qf)
            r2.pack(fill=tk.X, padx=6, pady=(1 if COMPACT_UI else 6))
            ttk.Label(r2, text=label_out, width=16).pack(side=tk.LEFT)
            ttk.Entry(r2, textvariable=var_out, width=34, state="readonly").pack(side=tk.LEFT)

        add_pair("N hedef (kN)", self.N_target_var, "→ M, c sonucu", self.N2M_res_var)
        add_pair("M hedef (kN·m)", self.M_target_var, "→ N, c sonucu", self.M2N_res_var)

        # Çizim Seçenekleri
        of = ttk.LabelFrame(left, text="Çizim Seçenekleri")
        of.pack(fill=tk.X, pady=(0, 6 if COMPACT_UI else 8))
        ttk.Checkbutton(of, text="TS500 N=0.9 fcd·b·h", variable=self.show_TS).pack(anchor="w", padx=6)
        ttk.Checkbutton(of, text="TBDY  N=0.4 fck·b·h", variable=self.show_TB).pack(anchor="w", padx=6)
        ttk.Checkbutton(of, text="e_min = 15 + 0.03 h", variable=self.show_em).pack(anchor="w", padx=6)

        # Sağ taraf: grafik
        right = ttk.Frame(self, padding=(0, 8, 8, 8))
        right.pack(side=tk.RIGHT, fill=tk.BOTH, expand=True)
        self.state_var = tk.StringVar(value="")
        ttk.Label(right, textvariable=self.state_var, font=("Segoe UI", 10)).pack(side=tk.BOTTOM, anchor="w", padx=8)
        self.fig = Figure(figsize=(6.6, 7.4), dpi=100)
        gs = self.fig.add_gridspec(2, 3, height_ratios=[1.65, 1.0], width_ratios=[0.8, 1.0, 1.25])
        self.ax = self.fig.add_subplot(gs[0, :])
        self.ax_sec = self.fig.add_subplot(gs[1, 0])       # kesit
        self.ax_eps = self.fig.add_subplot(gs[1, 1])       # birim şekil değiştirme
        self.ax_sig = self.fig.add_subplot(gs[1, 2])       # gerilme bloğu, kuvvetler
        self.canvas = FigureCanvasTkAgg(self.fig, master=right)
        self.canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)
        self.canvas.mpl_connect("motion_notify_event", self._on_move)
        self.canvas.mpl_connect("button_press_event", self._on_click)

    def _build_donati_slots(self):
        # Önceki değerleri koru (n değişince girilenler kaybolmasın)
        old = [[e.get() for e in row] for row in self.row_entries]

        for w in self.donati_inner.winfo_children():
            w.destroy()
        self.row_entries.clear()

        head = ttk.Frame(self.donati_inner)
        head.pack(fill=tk.X, padx=6, pady=(2 if COMPACT_UI else 4, 0))
        ttk.Label(head, text="#", width=3).grid(row=0, column=0)
        for col, txt in enumerate(["Adet", "φ (mm)", "x (mm)"], start=1):
            ttk.Label(head, text=txt, width=10).grid(row=0, column=col)

        try:
            n = int(self.n_var.get())
        except (tk.TclError, ValueError):
            n = len(old) or 3
        n = min(50, max(1, n))
        self.n_var.set(n)

        for i in range(n):
            row = ttk.Frame(self.donati_inner)
            row.pack(fill=tk.X, padx=6, pady=(1 if COMPACT_UI else 2))
            ttk.Label(row, text=str(i + 1), width=3).pack(side=tk.LEFT)
            if i < len(old):
                vals = old[i]
            else:
                vals = DEFAULT_ROWS[i] if i < len(DEFAULT_ROWS) else ("2", "20", "0")
            entries = []
            for v in vals:
                e = ttk.Entry(row, width=9)
                e.insert(0, v)
                e.pack(side=tk.LEFT, padx=(0, 8))
                e.bind("<KeyRelease>", lambda _e: self._draw_rebar_preview())
                e.bind("<Return>", lambda _e: self._draw())
                entries.append(e)
            self.row_entries.append(tuple(entries))
        self._draw_rebar_preview()

        self.donati_inner.update_idletasks()
        self.donati_canvas.configure(scrollregion=self.donati_canvas.bbox("all"))

    # ✅ Excel okununca slot sayısını otomatik ayarla
    def _load_rebar_from_excel(self):
        path = filedialog.askopenfilename(
            title="Excel dosyası seç",
            filetypes=[("Excel", "*.xlsx *.xlsm *.xls"), ("All files", "*.*")]
        )
        if not path:
            return

        try:
            rows, skipped = read_rebar_from_excel(path, max_rows=50)

            n = len(rows)
            self.n_var.set(n)          # slot sayısını otomatik yap
            self._build_donati_slots() # slotları n'e göre yeniden oluştur
            self._set_rows([[f"{v:g}" for v in r] for r in rows])

            messagebox.showinfo(
                "Excel Okuma",
                f"{n} satır yüklendi (maks 50).\nA = adet, B = çap φ, C = x\nAtlanan satır: {skipped}"
            )
            self._draw()

        except Exception as e:
            messagebox.showerror("Excel Okuma Hatası", f"Excel'den okunamadı:\n{e}")

    def _set_rows(self, rows):
        for entries, vals in zip(self.row_entries, rows):
            for e, v in zip(entries, vals):
                e.delete(0, tk.END)
                e.insert(0, v)
        self._draw_rebar_preview()

    def _draw_rebar_preview(self):
        """Girilen donatıyı ölçekli çizer; eksik ya da hatalı satırları atlar."""
        if not hasattr(self, "preview"):
            return
        cv = self.preview
        cv.delete("all")

        def num(raw):
            try:
                v = float(str(raw).strip().replace(",", "."))
                return v if np.isfinite(v) else None
            except ValueError:
                return None

        b, h = num(self.getvar(str(self.b_var))), num(self.getvar(str(self.h_var)))
        if not b or not h or b <= 0 or h <= 0:
            self.preview_note.config(text="Önce b ve h girin")
            return
        rows = []
        for i, entries in enumerate(self.row_entries):
            v = [num(e.get()) for e in entries]
            if None not in v:
                rows.append((i, *v))
        bars, tight = bar_layout(rows, b, h)

        W, H = max(cv.winfo_width(), 200), 165
        k = min((W - 130) / b, (H - 40) / h)
        w, hh = b * k, h * k
        x0, y0 = (W - 50 - w) / 2, (H - hh) / 2
        cv.create_rectangle(x0, y0, x0 + w, y0 + hh, outline="#667", width=2, fill="#f2f4f8")
        for _i, phi, x, y in bars:
            r, cx, cy = max(2.0, phi * k / 2), x0 + (y + b / 2) * k, y0 + (h / 2 - x) * k
            cv.create_oval(cx - r, cy - r, cx + r, cy + r, fill="#141a2e", outline="")
        labels, drawn, prev = {}, {q[0] for q in bars}, -1e9
        for i, n, phi, x in rows:
            if i in drawn:
                labels.setdefault(x, []).append(f"{n:g}φ{phi:g}")
        for x in sorted(labels, reverse=True):
            y = y0 + (h / 2 - x) * k
            if y - prev >= 13:
                cv.create_text(x0 + w + 8, y, text=" + ".join(labels[x]), anchor="w", font=("Segoe UI", 9))
                prev = y
        cv.create_text(x0 + w / 2, y0 - 9, text=f"üst yüz (x = +{h / 2:g})", font=("Segoe UI", 8), fill="#667")
        cv.create_text(x0 + w / 2, y0 + hh + 9, text=f"b = {b:g} mm, h = {h:g} mm", font=("Segoe UI", 8), fill="#667")
        total = sum(bar_area(n, phi) for i, n, phi, _x in rows if i in drawn)
        note = f"ΣAs = {total:.0f} mm², ρ = %{100 * total / (b * h):.2f}"
        if tight:
            note = "Genişliğe sığmıyor: x = " + ", ".join(f"{x:g}" for x in tight) + " mm"
        self.preview_note.config(text=note)

    # ---------- Eğri üzerinde gezinme ----------
    def _pick(self, event):
        """İmlece ekranda en yakın eğri noktasının (c, yüz) değerini seçer."""
        if self.last is None or event.inaxes is not self.ax:
            return False
        NMC = self.last[1]["NMC"]
        pts = self.ax.transData.transform(NMC[:, [1, 0]])
        i, t = nearest_on_curve(event.x, event.y, pts[:, 0], pts[:, 1])
        c = _interp_c(NMC[i, 2], NMC[i + 1, 2], t)
        side = NMC[i, 3]
        if not np.isfinite(c):                              # saf çekmeye komşu parça: yakın uca git
            j = i if t < 0.5 else i + 1
            c, side = NMC[j, 2], NMC[j, 3]
        self.state_c = (c, side)
        return True

    def _on_move(self, event):
        if not self.pinned and event.button is None and self._pick(event):
            self._draw_state()

    def _on_click(self, event):
        if event.button == 1 and self._pick(event):
            self.pinned = not self.pinned
            self._draw_state()

    def _draw_state(self):
        """Seçili nokta için kesit, birim şekil değiştirme, gerilme bloğu ve kuvvetler."""
        params, res = self.last
        b, h = params["b"], params["h"]
        st = section_state(*self.state_c, params, res)
        c, side, pure = st["c"], st["side"], not np.isfinite(st["c"])
        As = np.array(params["As"], float)
        x_of = lambda d: side * (h / 2 - d)                 # basınç yüzünden derinlik -> x

        self.cursor.set_data([st["M"]], [st["N"]])
        self.cursor.set_markerfacecolor("black" if self.pinned else "tab:blue")

        for ax, ttl in ((self.ax_sec, "Kesit"), (self.ax_eps, "Birim şekil değiştirme (‰)"),
                        (self.ax_sig, "Gerilme bloğu, kuvvetler (kN)")):
            ax.clear()
            ax.set_title(ttl, fontsize=9)
            ax.set_ylim(-0.62 * h, 0.62 * h)
            ax.axis("off")

        # Kesit
        ax = self.ax_sec
        ax.set_aspect("equal", adjustable="box", anchor="C")
        ax.set_xlim(-0.65 * b, 0.65 * b)
        if st["a"] > 0:
            ax.add_patch(Rectangle((-b / 2, min(x_of(0), x_of(st["a"]))), b, st["a"], color=C_COMP, alpha=0.18, lw=0))
        ax.add_patch(Rectangle((-b / 2, -h / 2), b, h, fill=False, ec="0.35", lw=1.4))
        rows = [(i, n, phi, x) for i, (n, phi, x) in enumerate(zip(params["n"], params["phi"], params["xi"]))]
        for i, phi, x, y in bar_layout(rows, b, h)[0]:
            ax.add_patch(Circle((y, x), max(phi / 2, 0.012 * h), color=C_COMP if st["F"][i] >= 0 else C_TENS, lw=0))
        if not pure:
            ax.text(0, side * 0.56 * h, f"basınç yüzü ({'üst' if side > 0 else 'alt'})",
                    ha="center", va="center", fontsize=7.5, color="0.4")

        # Birim şekil değiştirme
        ax = self.ax_eps
        ax.plot([0, 0], [-h / 2, h / 2], color="0.45", lw=1.2)
        ax.set_xlim(-1.25, 1.25)
        if pure:
            ax.fill_betweenx([-h / 2, h / 2], -0.6, 0, color=C_TENS, alpha=0.15, lw=0)
            ax.plot([-0.6, -0.6], [-h / 2, h / 2], color=C_TENS, ls="--")
            ax.text(-0.3, -0.56 * h, "|ε| ≥ εyd", ha="center", va="center", fontsize=8)
        else:
            d = np.linspace(0, h, 201)
            e = steel_strain(d, c, h)
            sc = 1.0 / min(0.02, max(0.003, np.abs(e).max()))   # ‰20'den büyük uzama çizimde kesilir, değeri yazılır
            xs, es = x_of(d), np.clip(e * sc, -1, 1)
            ax.fill_betweenx(xs, 0, es, where=es >= 0, color=C_COMP, alpha=0.18, lw=0)
            ax.fill_betweenx(xs, 0, es, where=es <= 0, color=C_TENS, alpha=0.18, lw=0)
            vis = np.abs(e * sc) <= 1.0 + 1e-9
            ax.plot(e[vis] * sc, xs[vis], color="0.1", lw=1.6)
            ey = res["fyd"] / params["E"]
            for v in (-ey, ey):
                if abs(v * sc) <= 1:
                    ax.plot([v * sc] * 2, [-h / 2, h / 2], color="0.5", ls=":", lw=1)
            for depth, e0 in ((0.0, e[0]), (h, e[-1])):
                ax.text(np.clip(e0 * sc, -0.95, 0.95), np.sign(x_of(depth)) * 0.56 * h, f"{1000 * e0:.2f}",
                        ha="center", va="center", fontsize=8, fontweight="bold")
            prev = np.inf
            for i in np.argsort(-x_of(st["d"])):
                if As[i] <= 0:
                    continue
                v, x = st["eps"][i], x_of(st["d"][i])
                if abs(v * sc) <= 1:
                    ax.plot(v * sc, x, "o", ms=5, color=C_COMP if v >= 0 else C_TENS, mec="white", mew=0.8)
                if prev - x >= 0.07 * h:
                    ax.text(-0.06 if v >= 0 else 0.06, x, f"{1000 * v:.2f}", fontsize=7.5, color="0.3",
                            ha="right" if v >= 0 else "left", va="center")
                    prev = x
            if c > h:
                ax.plot(EPS_C0 * sc, x_of(h / 3), "o", ms=8, mfc="none", mec="0.1")
                ax.text(-0.06, x_of(h / 3), "pivot 2‰", fontsize=7.5, color="0.3", ha="right", va="center")

        # Gerilme bloğu ve kuvvetler: basınç kesite doğru, çekme kesitten dışarı
        ax = self.ax_sig
        ax.set_xlim(-0.1, 1.75)
        ax.plot([0, 0], [-h / 2, h / 2], color="0.45", lw=1.2)
        levels = {}
        for depth, F in zip(st["d"], st["F"]):              # aynı seviyedeki satırların kuvveti toplanır
            levels[depth] = levels.get(depth, 0.0) + F
        forces = [(x_of(depth), F, False) for depth, F in levels.items()]
        if st["a"] > 0:
            ax.add_patch(Rectangle((0, min(x_of(0), x_of(st["a"]))), 0.55, st["a"], color=C_COMP, alpha=0.18, lw=0))
            ax.text(0, side * 0.56 * h, f"k3·fcd = {params['k3'] * res['fcd']:.1f} MPa,  a = {st['a']:.0f} mm",
                    fontsize=7.5, color="0.3", va="center")
            forces.append((x_of(st["a"] / 2), st["Fc"], True))
        Fmax = max([abs(f[1]) for f in forces] + [1.0])
        forces = sorted((f for f in forces if abs(f[1]) >= 0.05), key=lambda f: -f[0])
        prev = np.inf
        for x, F, concrete in forces:
            L = max(0.12, abs(F) / Fmax)
            tail, head = ((L, x), (0, x)) if F > 0 else ((0, x), (L, x))
            ax.annotate("", xy=head, xytext=tail, arrowprops=dict(
                arrowstyle="-|>", color=C_COMP if F > 0 else C_TENS, lw=2.4 if concrete else 1.5, shrinkA=0, shrinkB=0))
            tx = x
            if prev - tx < 0.08 * h:
                if len(forces) > 7:
                    continue
                tx = prev - 0.08 * h
            prev = tx
            Lt = max([L] + [max(0.12, abs(g[1]) / Fmax) for g in forces if abs(g[0] - tx) < 0.08 * h])
            ax.text(Lt + 0.05, tx, f"{'Fc ' if concrete else ''}{F:.0f}", va="center", fontsize=8,
                    fontweight="bold" if concrete else "normal")

        # Tarafsız eksen
        if not pure and c <= h:
            for ax in (self.ax_sec, self.ax_eps, self.ax_sig):
                ax.axhline(x_of(c), color="0.2", ls="--", lw=0.8)

        ecc = f"{1000 * abs(st['M'] / st['N']):.0f} mm" if abs(st["N"]) > 1 else "∞"
        c_txt = "—" if pure else ("∞ (≈ saf basınç)" if c > 20 * h else f"{c:.1f} mm")
        self.state_var.set(
            f"N = {st['N']:.1f} kN    M = {st['M']:.1f} kN·m    c = {c_txt}    a = {st['a']:.1f} mm    |M/N| = {ecc}\n"
            f"{failure_text(st, params, res)}    ({'sabitlendi, bırakmak için tıklayın' if self.pinned else 'grafikte gezin, sabitlemek için tıklayın'})")
        self.canvas.draw_idle()

    def _gather_params(self):
        """Girdileri okur ve doğrular. Hatalı girdide None döner (hata mesajı gösterilir).
        Eski sürümde geçersiz/boş donatı değerleri sessizce 0 ya da varsayılan değerlerle
        değiştiriliyordu; artık kullanıcıya hangi satırın hatalı olduğu söyleniyor."""
        errors = []

        def _num(label, raw):
            s = str(raw).strip().replace(",", ".")
            try:
                v = float(s)
                if not np.isfinite(v):                      # "nan", "inf"
                    raise ValueError
                return v
            except ValueError:
                errors.append(f"{label}: sayı değil ('{raw}')")
                return None

        def _var_raw(v):
            try:
                return v.get()
            except tk.TclError:
                # DoubleVar'a "1,5" gibi değer yazılınca get() hata verir; ham metni al
                return self.getvar(str(v))

        names = ["b", "h", "fck", "fyk", "γc", "γs", "E", "k3"]
        vars_ = [self.b_var, self.h_var, self.fck_var, self.fyk_var,
                 self.gC_var, self.gS_var, self.E_var, self.k3_var]
        b, h, fck, fyk, gC, gS, E, k3 = (_num(nm, _var_raw(v)) for nm, v in zip(names, vars_))

        for nm, val in zip(names, [b, h, fck, fyk, gC, gS, E, k3]):
            if val is not None and val <= 0:
                errors.append(f"{nm} sıfırdan büyük olmalı")
        if k3 is not None and k3 > 1:
            errors.append("k3 en fazla 1 olabilir")

        ns, phis, As, xi = [], [], [], []
        for i, (eN, eP, eX) in enumerate(self.row_entries, start=1):
            n = _num(f"Satır {i} adet", eN.get())
            phi = _num(f"Satır {i} çap", eP.get())
            x = _num(f"Satır {i} x", eX.get())
            if n is not None and (n < 0 or n != int(n)):
                errors.append(f"Satır {i}: adet tam sayı olmalı")
            if phi is not None and phi <= 0:
                errors.append(f"Satır {i}: çap sıfırdan büyük olmalı")
            if x is not None and h is not None and h > 0 and abs(x) > h / 2:
                errors.append(f"Satır {i}: x = {x:g} mm kesit dışında (|x| ≤ h/2 = {h / 2:g})")
            ns.append(n)
            phis.append(phi)
            As.append(None if n is None or phi is None else bar_area(n, phi))
            xi.append(x)

        if not errors and sum(As) <= 0:
            errors.append("Toplam donatı alanı sıfır")

        if errors:
            messagebox.showerror("Girdi Hatası", "\n".join(errors[:12]))
            return None

        return {"b": b, "h": h, "fck": fck, "fyk": fyk, "gC": gC, "gS": gS, "E": E, "k3": k3,
                "n": ns, "phi": phis, "As": As, "xi": xi}

    def _draw(self):
        params = self._gather_params()
        if params is None:
            return

        res = build_curve(params)
        self.last = (params, res)
        NMC = res["NMC"]
        Nmax_TS500 = res["Nmax_TS500"]
        Nmax_TBDY = res["Nmax_TBDY"]
        e_min = res["e_min"]

        N_arr = NMC[:, 0]
        M_arr = NMC[:, 1]
        c_arr = NMC[:, 2]
        s_arr = NMC[:, 3]

        self.ax.clear()
        self.ax.plot(M_arr, N_arr, lw=2, label="N–M etkileşim eğrisi")
        self.ax.fill(M_arr, N_arr, alpha=0.08)
        self.ax.axvline(0, color="gray", lw=0.8)
        self.ax.axhline(0, color="gray", lw=0.8)

        if self.show_TS.get():
            self.ax.axhline(Nmax_TS500, color="r", ls="--", lw=1.3, label=f"TS500 (0.9·fcd·Ac): {Nmax_TS500:.0f} kN")
        if self.show_TB.get():
            self.ax.axhline(Nmax_TBDY, color="b", ls="--", lw=1.3, label=f"TBDY (0.4·fck·Ac): {Nmax_TBDY:.0f} kN")
        if self.show_em.get():
            Nmax_diag = float(np.max(N_arr[np.isfinite(N_arr)]))
            N_vals = np.array([0.0, Nmax_diag])
            M_vals = N_vals * e_min / 1000.0
            self.ax.plot(M_vals, N_vals, "g--", lw=1.8, label=f"e_min={e_min:.0f} mm")
            self.ax.plot(-M_vals, N_vals, "g--", lw=1.8)

        sol_sel = None
        # N hedef -> M,c
        Nt = self.N_target_var.get().strip()
        if Nt:
            try:
                N0 = float(Nt.replace(",", "."))
                sols = interp_M_given_N_with_c(N0, M_arr, N_arr, c_arr, s_arr)
                self.ax.axhline(N0, color="tab:purple", ls=":", lw=1.2)
                for m, n, c, s in sols:
                    self.ax.plot(m, n, "o", color="tab:purple", ms=6)
                if sols:
                    sol_sel = sols[0][2:]
                self.N2M_res_var.set("; ".join(f"M={m:.2f} kN·m, c={_fmt_c(c, s)}" for m, _, c, s in sols)
                                     if sols else "Kesişim yok (kapasite dışı)")
            except ValueError:
                self.N2M_res_var.set("Geçersiz sayı")
        else:
            self.N2M_res_var.set("—")

        # M hedef -> N,c
        Mt = self.M_target_var.get().strip()
        if Mt:
            try:
                M0 = float(Mt.replace(",", "."))
                sols = interp_N_given_M_with_c(M0, M_arr, N_arr, c_arr, s_arr)
                self.ax.axvline(M0, color="tab:orange", ls=":", lw=1.2)
                for m, n, c, s in sols:
                    self.ax.plot(m, n, "s", color="tab:orange", ms=6)
                if sols and sol_sel is None:
                    sol_sel = sols[0][2:]
                self.M2N_res_var.set("; ".join(f"N={n:.1f} kN, c={_fmt_c(c, s)}" for _, n, c, s in sols)
                                     if sols else "Kesişim yok (kapasite dışı)")
            except ValueError:
                self.M2N_res_var.set("Geçersiz sayı")
        else:
            self.M2N_res_var.set("—")

        self.ax.text(0.995, 0.015, "© 2026 Tolga Yılmaz", transform=self.ax.transAxes,
                     ha="right", va="bottom", fontsize=8, color="0.4")
        self.ax.set_title("N–M Etkileşim Diyagramı", pad=8)
        self.ax.set_xlabel("M (kN·m)")
        self.ax.set_ylabel("N (kN)")
        self.ax.grid(True, alpha=0.4)
        self.ax.legend(loc="upper right", fontsize=8, frameon=True,
                       framealpha=0.9, facecolor="white", edgecolor="gray")

        # Seçili nokta: önce sorgu çözümü, yoksa önceki seçim, o da yoksa en büyük moment
        query = (Nt, Mt)
        if sol_sel is not None and query != getattr(self, "_last_query", ("", "")):
            self.state_c = sol_sel
        elif self.state_c is None:
            i = int(np.argmax(M_arr))
            self.state_c = (c_arr[i], s_arr[i])
        self._last_query = query

        self.cursor, = self.ax.plot([], [], "o", ms=9, mfc="tab:blue", mec="white", mew=1.5, zorder=5)
        self._draw_state()
        self.fig.tight_layout()

    def _export_csv(self):
        params = self._gather_params()
        if params is None:
            return
        res = build_curve(params)
        NMC = res["NMC"]

        path = filedialog.asksaveasfilename(
            title="CSV olarak kaydet",
            defaultextension=".csv",
            filetypes=[("CSV", "*.csv")]
        )
        if not path:
            return

        try:
            import csv
            with open(path, "w", newline="", encoding="utf-8") as f:
                w = csv.writer(f)
                w.writerow(["# N–M–c Interaction Data"])
                w.writerow(["# N (kN)", "M (kN·m)", "c (mm)", "basınç yüzü"])
                for n, m, c, s in NMC:
                    c_str = "" if not np.isfinite(c) else f"{c:.6f}"
                    w.writerow([f"{n:.6f}", f"{m:.6f}", c_str, "+h/2" if s > 0 else "-h/2"])
            messagebox.showinfo("Dışa aktarım", f"CSV kaydedildi:\n{path}")
        except Exception as e:
            messagebox.showerror("Hata", f"CSV yazılamadı:\n{e}")

    def _reset_defaults(self):
        self.b_var.set(300.0); self.h_var.set(500.0)
        self.fck_var.set(30.0); self.fyk_var.set(420.0)
        self.gC_var.set(1.5); self.gS_var.set(1.15)
        self.E_var.set(200000.0); self.k3_var.set(0.85)

        self.n_var.set(3)
        self._build_donati_slots()

        self._set_rows(DEFAULT_ROWS)
        self.state_c, self.pinned = None, False

        self.N_target_var.set("")
        self.M_target_var.set("")
        self.N2M_res_var.set("—")
        self.M2N_res_var.set("—")

        self.show_TS.set(True)
        self.show_TB.set(True)
        self.show_em.set(True)

        self._draw()


if __name__ == "__main__":
    app = NMApp()
    app.mainloop()

