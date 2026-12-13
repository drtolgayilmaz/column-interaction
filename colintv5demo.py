# -*- coding: utf-8 -*-
# nm_gui_fullscreen.py

COMPACT_UI = True  # sol panel ve donatı bölümü daha kompakt

import re
import numpy as np
import tkinter as tk
from tkinter import ttk, messagebox, filedialog

import matplotlib
matplotlib.use("TkAgg")
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg
from matplotlib.figure import Figure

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
    Beton bloğu bu şeridi geçerken yer değiştiren beton sürekli düşülür (sıçrama olmaz)."""
    t = np.maximum(As_arr / b, 1e-9)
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
    return {"NMC": NMC, "Nmax_TS500": Nmax_TS500, "Nmax_TBDY": Nmax_TBDY, "e_min": e_min, "k1": k1}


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
    Bu sürüm: Excel BAŞLIKSIZ kabul edilir.
    - A sütunu -> As
    - B sütunu -> x (seviye)
    """
    df = pd.read_excel(path, sheet_name=0, dtype=object, header=None)

    if df.shape[1] < 2:
        raise ValueError("Excel'de en az iki sütun olmalı: As ve x/xi.")

    as_series = df.iloc[:, 0]
    x_series = df.iloc[:, 1]

    out_as, out_x = [], []
    skipped = 0

    for a, x in zip(as_series.values, x_series.values):
        a_f = _parse_float_any(a)
        x_f = _parse_float_any(x)
        if a_f is None or x_f is None:
            skipped += 1
            continue
        out_as.append(a_f)
        out_x.append(x_f)
        if len(out_as) >= max_rows:
            break

    if len(out_as) == 0:
        raise ValueError("Excel'den geçerli As-x satırı okunamadı (format/boş hücre olabilir).")

    used_cols = "Başlıksız okundu: A=As, B=x"
    return out_as, out_x, used_cols, skipped


# ======================================================
# 3. GUI
# ======================================================
class NMApp(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title("N–M Interaction (TS500 / TBDY / e_min)")
        self.geometry("1160x780")
        self.minsize(1020, 660)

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

        self.As_entries = []
        self.xi_entries = []

    def _build_layout(self):
        left = ttk.Frame(self, padding=(6 if COMPACT_UI else 8))
        left.pack(side=tk.LEFT, fill=tk.Y)

        # Genel Girdiler
        gf = ttk.LabelFrame(left, text="Genel Girdiler")
        gf.pack(fill=tk.X, pady=(0, 6 if COMPACT_UI else 8))

        def add_row(parent, label, var):
            r = ttk.Frame(parent)
            r.pack(fill=tk.X, padx=6, pady=(1 if COMPACT_UI else 2))
            ttk.Label(r, text=label, width=16).pack(side=tk.LEFT)
            ttk.Entry(r, textvariable=var, width=12).pack(side=tk.LEFT)

        for lbl, var in [
            ("b (mm)", self.b_var), ("h (mm)", self.h_var),
            ("fck (MPa)", self.fck_var), ("fyk (MPa)", self.fyk_var),
            ("γc", self.gC_var), ("γs", self.gS_var),
            ("E (MPa)", self.E_var), ("k3 (β)", self.k3_var)
        ]:
            add_row(gf, lbl, var)

        # Donatı sayısı + Excel
        nf = ttk.LabelFrame(left, text="Donatı Sırası")
        nf.pack(fill=tk.X, pady=(0, 6 if COMPACT_UI else 8))

        r = ttk.Frame(nf)
        r.pack(fill=tk.X, padx=6, pady=(1 if COMPACT_UI else 2))
        ttk.Label(r, text="n (adet)", width=16).pack(side=tk.LEFT)
        sp = ttk.Spinbox(
            r, from_=1, to=50, textvariable=self.n_var, width=10,
            command=self._build_donati_slots
        )
        sp.pack(side=tk.LEFT)
        sp.bind("<Return>", lambda e: self._build_donati_slots())

        r2 = ttk.Frame(nf)
        r2.pack(fill=tk.X, padx=6, pady=(3 if COMPACT_UI else 4))
        ttk.Button(r2, text="Slotları Yenile", command=self._build_donati_slots).pack(side=tk.LEFT, padx=(0, 6))
        ttk.Button(r2, text="Excel'den Oku (As, x)", command=self._load_rebar_from_excel).pack(side=tk.LEFT)

        # Scrollable donatı
        self.donati_container = ttk.LabelFrame(left, text="Donatı Katmanları (Asᵢ, xᵢ)")
        self.donati_container.pack(fill=tk.BOTH, expand=False, pady=(0, 6 if COMPACT_UI else 8))

        self.donati_canvas = tk.Canvas(self.donati_container, height=(200 if COMPACT_UI else 260))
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

        bf = ttk.Frame(left)
        bf.pack(fill=tk.X, pady=((2 if COMPACT_UI else 4), 0))
        ttk.Button(bf, text="Hesapla & Çiz", command=self._draw).pack(side=tk.LEFT, padx=4)
        ttk.Button(bf, text="CSV Dışa Aktar", command=self._export_csv).pack(side=tk.LEFT, padx=4)
        ttk.Button(bf, text="Reset", command=self._reset_defaults).pack(side=tk.LEFT, padx=4)

        # Sağ taraf: grafik
        right = ttk.Frame(self, padding=(0, 8, 8, 8))
        right.pack(side=tk.RIGHT, fill=tk.BOTH, expand=True)
        self.fig = Figure(figsize=(6.6, 5.4), dpi=100)
        self.ax = self.fig.add_subplot(111)
        self.canvas = FigureCanvasTkAgg(self.fig, master=right)
        self.canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True)

    def _build_donati_slots(self):
        # Önceki değerleri koru (n değişince girilenler kaybolmasın)
        old_As = [e.get() for e in self.As_entries]
        old_xi = [e.get() for e in self.xi_entries]

        for w in self.donati_inner.winfo_children():
            w.destroy()
        self.As_entries.clear()
        self.xi_entries.clear()

        head = ttk.Frame(self.donati_inner)
        head.pack(fill=tk.X, padx=6, pady=(2 if COMPACT_UI else 4, 0))
        ttk.Label(head, text="#", width=3).grid(row=0, column=0)
        ttk.Label(head, text="As (mm²)", width=(10 if COMPACT_UI else 12)).grid(row=0, column=1)
        ttk.Label(head, text="x (mm)", width=(10 if COMPACT_UI else 12)).grid(row=0, column=2)

        try:
            n = int(self.n_var.get())
        except (tk.TclError, ValueError):
            n = len(old_As) or 3
        n = min(50, max(1, n))
        self.n_var.set(n)

        default_As = [1592.0, 1061.0, 1592.0]
        default_xi = [-215.0, 0.0, 215.0]

        for i in range(n):
            row = ttk.Frame(self.donati_inner)
            row.pack(fill=tk.X, padx=6, pady=(1 if COMPACT_UI else 2))
            ttk.Label(row, text=str(i + 1), width=3).pack(side=tk.LEFT)

            eA = ttk.Entry(row, width=(10 if COMPACT_UI else 12))
            eX = ttk.Entry(row, width=(10 if COMPACT_UI else 12))
            eA.pack(side=tk.LEFT, padx=(4, 8))
            eX.pack(side=tk.LEFT)

            if i < len(old_As):
                eA.insert(0, old_As[i])
                eX.insert(0, old_xi[i])
            else:
                eA.insert(0, f"{default_As[i]}" if i < len(default_As) else "1000")
                eX.insert(0, f"{default_xi[i]}" if i < len(default_xi) else "0")

            self.As_entries.append(eA)
            self.xi_entries.append(eX)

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
            As_list, x_list, used_cols, skipped = read_rebar_from_excel(path, max_rows=50)

            n = min(len(As_list), 50)
            self.n_var.set(n)          # slot sayısını otomatik yap
            self._build_donati_slots() # slotları n'e göre yeniden oluştur

            for i in range(n):
                self.As_entries[i].delete(0, tk.END)
                self.As_entries[i].insert(0, f"{As_list[i]}")
                self.xi_entries[i].delete(0, tk.END)
                self.xi_entries[i].insert(0, f"{x_list[i]}")

            messagebox.showinfo(
                "Excel Okuma",
                f"{n} satır yüklendi (maks 50).\n{used_cols}\nAtlanan satır: {skipped}"
            )
            self._draw()

        except Exception as e:
            messagebox.showerror("Excel Okuma Hatası", f"Excel'den okunamadı:\n{e}")

    def _gather_params(self):
        """Girdileri okur ve doğrular. Hatalı girdide None döner (hata mesajı gösterilir).
        Eski sürümde geçersiz/boş donatı değerleri sessizce 0 ya da varsayılan değerlerle
        değiştiriliyordu; artık kullanıcıya hangi satırın hatalı olduğu söyleniyor."""
        errors = []

        def _num(label, raw):
            s = str(raw).strip().replace(",", ".")
            try:
                return float(s)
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

        As, xi = [], []
        for i, (eA, eX) in enumerate(zip(self.As_entries, self.xi_entries), start=1):
            a = _num(f"Satır {i} As", eA.get())
            x = _num(f"Satır {i} x", eX.get())
            if a is not None and a < 0:
                errors.append(f"Satır {i}: As negatif olamaz")
            if x is not None and h is not None and h > 0 and abs(x) > h / 2:
                errors.append(f"Satır {i}: x = {x:g} mm kesit dışında (|x| ≤ h/2 = {h / 2:g})")
            As.append(a)
            xi.append(x)

        if not errors and sum(As) <= 0:
            errors.append("Toplam donatı alanı sıfır")

        if errors:
            messagebox.showerror("Girdi Hatası", "\n".join(errors[:12]))
            return None

        return {"b": b, "h": h, "fck": fck, "fyk": fyk, "gC": gC, "gS": gS, "E": E, "k3": k3,
                "As": As, "xi": xi}

    def _draw(self):
        params = self._gather_params()
        if params is None:
            return

        res = build_curve(params)
        NMC = res["NMC"]
        Nmax_TS500 = res["Nmax_TS500"]
        Nmax_TBDY = res["Nmax_TBDY"]
        e_min = res["e_min"]

        N_arr = NMC[:, 0]
        M_arr = NMC[:, 1]
        c_arr = NMC[:, 2]
        s_arr = NMC[:, 3]

        self.ax.clear()
        self.ax.plot(M_arr, N_arr, lw=2, label="N–M interaction")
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

        # N hedef -> M,c
        Nt = self.N_target_var.get().strip()
        if Nt:
            try:
                N0 = float(Nt.replace(",", "."))
                sols = interp_M_given_N_with_c(N0, M_arr, N_arr, c_arr, s_arr)
                self.ax.axhline(N0, color="tab:purple", ls=":", lw=1.2)
                for m, n, c, s in sols:
                    self.ax.plot(m, n, "o", color="tab:purple", ms=6)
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
                self.M2N_res_var.set("; ".join(f"N={n:.1f} kN, c={_fmt_c(c, s)}" for _, n, c, s in sols)
                                     if sols else "Kesişim yok (kapasite dışı)")
            except ValueError:
                self.M2N_res_var.set("Geçersiz sayı")
        else:
            self.M2N_res_var.set("—")

        self.ax.set_title("N–M Interaction Diagram", pad=8)
        self.ax.set_xlabel("M (kN·m)")
        self.ax.set_ylabel("N (kN)")
        self.ax.grid(True, alpha=0.4)
        self.ax.legend(loc="upper right", fontsize=8, frameon=True,
                       framealpha=0.9, facecolor="white", edgecolor="gray")

        self.fig.tight_layout()
        self.canvas.draw_idle()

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

        defaults_As = ["1592", "1061", "1592"]
        defaults_xi = ["-215", "0", "215"]

        for i, e in enumerate(self.As_entries):
            e.delete(0, tk.END)
            e.insert(0, defaults_As[i] if i < 3 else "1000")
        for i, e in enumerate(self.xi_entries):
            e.delete(0, tk.END)
            e.insert(0, defaults_xi[i] if i < 3 else "0")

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

