# HW3：以 LCCDE 實作低通濾波器及取樣率轉換

**學號：711581119　姓名：方景鋐**

將 44.1 kHz、雙聲道、16-bit PCM 音樂訊號轉成 8 kHz、雙聲道、16-bit PCM。採用題目指定的升取樣倍率 $L=80$、降取樣倍率 $M=441$、FIR 長度 $P=1025$。所有訊號產生、濾波器設計、轉換、頻譜計算及驗證均以 C 實作；Python 僅讀取 C 輸出的 CSV 繪圖。

## 1. 題目與檔案

依據 [2026 年 README](https://github.com/cychiang-ntpu/dsp2026/blob/master/assignments/hw3_sampling_rate_lccde/README.md) 與 [題目投影片](https://github.com/cychiang-ntpu/dsp2026/blob/master/assignments/hw3_sampling_rate_lccde/DSP-Assignment-3%2820261210%29.pptx)。投影片沿用舊版部分文字，長度與索引依今年 README： # HW3：以 LCCDE 實作低通濾波器及取樣率轉換

**學號：711581119　姓名：方景鋐**

將 44.1 kHz、雙聲道、16-bit PCM 音樂訊號轉成 8 kHz、雙聲道、16-bit PCM。採用題目指定的升取樣倍率 $L=80$、降取樣倍率 $M=441$、FIR 長度 $P=1025$。所有訊號產生、濾波器設計、轉換、頻譜計算及驗證均以 C 實作；Python 僅讀取 C 輸出的 CSV 繪圖。

## 1. 題目與檔案

依據 [2026 年 README](https://github.com/cychiang-ntpu/dsp2026/blob/master/assignments/hw3_sampling_rate_lccde/README.md) 與 [題目投影片](https://github.com/cychiang-ntpu/dsp2026/blob/master/assignments/hw3_sampling_rate_lccde/DSP-Assignment-3%2820261210%29.pptx)。投影片沿用舊版部分文字，長度與索引依今年 n=0,\ldots,P-1`$ ，共 1025 點，並非 1026 點。

| 檔案 | 用途 |
|---|---|
| `hw3.c` | C11 主程式，含 demo、convert、analyze、selftest 四種模式 |
| `input.wav` | C 產生的原創 4 秒雙聲道合成旋律，44.1 kHz／16-bit PCM |
| `output.wav` | 實際轉換結果，8 kHz／16-bit PCM，保留雙聲道 |
| `plot_results.py` | 只讀 CSV 畫圖，不設計濾波器、不重取樣、不做 FFT |
| `figures/` | 已產生的五張圖，GitHub 可直接查看 |
| `results/selftest.txt` | C 自動測試完整紀錄 |
| `results/conversion.txt` | 取樣數、濾波器參數、延遲及削波紀錄 |
| `results/tone_test.csv` | 單頻測試的理論與實測增益 |
| `results/audio_metrics.csv` | 實際 PCM WAV 的取樣率、長度、peak、RMS |
| `Makefile`、`build_msvc.cmd`、`run_demo.cmd` | Linux/macOS 與 Windows 的編譯、執行指令 |

為避免儲存大量可重建資料，係數、頻率響應、波形及 STFT 的中間 CSV 不納入版本控制；執行 `analyze` 即可產生。WAV、PNG 與精簡測試紀錄已直接提交，不必先執行程式才看得到結果。

## 2. 取樣率與截止頻率推導

### 2.1 升降取樣倍率

有理數取樣率轉換滿足

$$
F_{s,\mathrm{out}}=\frac{L}{M}F_{s,\mathrm{in}}.
$$

因此

$$
\frac{L}{M}=\frac{8000}{44100}=\frac{80}{441},\qquad L=80,\quad M=441.
$$

插入零值後的中間取樣率為

$$
F_{s,h}=L F_{s,\mathrm{in}}=80\times44100=3\,528\,000\ \mathrm{Hz}.
$$

先升取樣，再低通濾波，最後降取樣。兩個聲道使用相同係數，各自計算，沒有混成單聲道。

### 2.2 為什麼截止頻率是 $\pi/441$？

以下的數位角頻率都以**中間取樣率 3.528 MHz** 正規化：

- 插零使原輸入的基本頻帶壓縮到 $|\omega|\leq\pi/L$，低通需要抑制頻譜影像。
- 每 $M$ 點保留一點前，必須限制在 $|\omega|\leq\pi/M$，才符合降取樣的理想防混疊條件。

同時滿足兩者，理想截止頻率應取

$$
\omega_c=\min\left(\frac{\pi}{L},\frac{\pi}{M}\right)
=\frac{\pi}{441}\approx0.00712379\ \mathrm{rad/sample}.
$$

換算回實際頻率：

$$
f_c=\frac{\omega_c}{2\pi}F_{s,h}
=\frac{3\,528\,000}{882}=4000\ \mathrm{Hz}.
$$

這也是 8 kHz 輸出的 Nyquist 頻率。不能拿 $\pi/441$ 再乘原本的 44.1 kHz 來換算，因為濾波器位於升取樣之後。

### 2.3 為什麼低通濾波器的增益是 $L$？

插零序列定義為

$$
u[n]=\begin{cases}
x[n/L],&n\equiv0\pmod L,\\
0,&\text{otherwise}.
\end{cases}
$$

以常數輸入 $x[n]=A$ 為例，每 $L$ 個高取樣率樣本只有一個值是 $A$，其平均變成 $A/L$。要讓內插後的低頻幅度回到 $A$，理想低通通帶需要增益 $L=80$。這是在補償插零，不是將最後的音量放大 80 倍。

有限長度的濾波器會有微小相位分支增益差異，因此即使總係數和為 80，也不代表每一個常數輸出樣本完全相同；第 7 節有量測此誤差。

## 3. 1025 點 FIR 設計與 LCCDE

採用 Hamming window：

$$
w[n]=0.54-0.46\cos\left(\frac{2\pi n}{P-1}\right),\quad 0\leq n\leq1024.
$$

對稱中心 $D=(P-1)/2=512$，先計算題目給的單位增益原型

$$
g[n]=\begin{cases}
\dfrac{\sin[\omega_c(n-D)]}{\pi(n-D)}w[n],&n\neq D,\\
\dfrac{\omega_c}{\pi}w[D],&n=D.
\end{cases}
$$

中心點以極限值處理，避免 $0/0$。有限長截斷後，原型係數和不恰好是 1，本次為

$$
S=\sum_{n=0}^{1024}g[n]=0.907666310758.
$$

因此實作採用 DC 正規化：

$$
h[n]=\frac{L}{S}g[n],\qquad \sum_{n=0}^{1024}h[n]=80.
$$

其中比例常數 $L/S=88.1381175568$。這比直接取 $80g[n]$ 多了一個有限長濾波器的 DC 修正；直接乘 80 的 DC 增益約為 72.6133。本修正只縮放整條響應，保留指定的截止設計值、Hamming window 和 1025 點長度。

FIR 的線性常係數差分方程式（LCCDE）為

$$
v[n]=\sum_{k=0}^{1024}h[k]u[n-k]
=h[0]u[n]+h[1]u[n-1]+\cdots+h[1024]u[n-1024].
$$

初始狀態為零，輸入範圍外視為零。沒有回授項，所以它是 FIR；其系統函數為

$$
H(z)=\sum_{k=0}^{1024}h[k]z^{-k}.
$$

由於 $h[k]=h[1024-k]$，具有線性相位，群延遲為中間取樣率的 512 點：

$$
\tau=\frac{512}{3\,528\,000}\approx0.145125\ \mathrm{ms}
=\frac{512}{441}\text{ 個輸出取樣間隔}.
$$

![FIR impulse response](figures/impulse_response.png)

## 4. 多相觀點與略過零值運算

降取樣後

$$
y[m]=v[mM]=\sum_{k=0}^{1024}h[k]u[mM-k].
$$

只有 $mM-k$ 是 $L$ 的倍數時， # HW3：以 LCCDE 實作低通濾波器及取樣率轉換

**學號：711581119　姓名：方景鋐**

將 44.1 kHz、雙聲道、16-bit PCM 音樂訊號轉成 8 kHz、雙聲道、16-bit PCM。採用題目指定的升取樣倍率 $L=80$、降取樣倍率 $M=441$、FIR 長度 $P=1025$。所有訊號產生、濾波器設計、轉換、頻譜計算及驗證均以 C 實作；Python 僅讀取 C 輸出的 CSV 繪圖。

## 1. 題目與檔案

依據 [2026 年 README](https://github.com/cychiang-ntpu/dsp2026/blob/master/assignments/hw3_sampling_rate_lccde/README.md) 與 [題目投影片](https://github.com/cychiang-ntpu/dsp2026/blob/master/assignments/hw3_sampling_rate_lccde/DSP-Assignment-3%2820261210%29.pptx)。投影片沿用舊版部分文字，長度與索引依今年 README： # HW3：以 LCCDE 實作低通濾波器及取樣率轉換

**學號：711581119　姓名：方景鋐**

將 44.1 kHz、雙聲道、16-bit PCM 音樂訊號轉成 8 kHz、雙聲道、16-bit PCM。採用題目指定的升取樣倍率 $L=80$、降取樣倍率 $M=441$、FIR 長度 $P=1025$。所有訊號產生、濾波器設計、轉換、頻譜計算及驗證均以 C 實作；Python 僅讀取 C 輸出的 CSV 繪圖。

## 1. 題目與檔案

依據 [2026 年 README](https://github.com/cychiang-ntpu/dsp2026/blob/master/assignments/hw3_sampling_rate_lccde/README.md) 與 [題目投影片](https://github.com/cychiang-ntpu/dsp2026/blob/master/assignments/hw3_sampling_rate_lccde/DSP-Assignment-3%2820261210%29.pptx)。投影片沿用舊版部分文字，長度與索引依今年 n=0,\ldots,P-1`$ ，共 1025 點，並非 1026 點。

| 檔案 | 用途 |
|---|---|
| `hw3.c` | C11 主程式，含 demo、convert、analyze、selftest 四種模式 |
| `input.wav` | C 產生的原創 4 秒雙聲道合成旋律，44.1 kHz／16-bit PCM |
| `output.wav` | 實際轉換結果，8 kHz／16-bit PCM，保留雙聲道 |
| `plot_results.py` | 只讀 CSV 畫圖，不設計濾波器、不重取樣、不做 FFT |
| `figures/` | 已產生的五張圖，GitHub 可直接查看 |
| `results/selftest.txt` | C 自動測試完整紀錄 |
| `results/conversion.txt` | 取樣數、濾波器參數、延遲及削波紀錄 |
| `results/tone_test.csv` | 單頻測試的理論與實測增益 |
| `results/audio_metrics.csv` | 實際 PCM WAV 的取樣率、長度、peak、RMS |
| `Makefile`、`build_msvc.cmd`、`run_demo.cmd` | Linux/macOS 與 Windows 的編譯、執行指令 |

為避免儲存大量可重建資料，係數、頻率響應、波形及 STFT 的中間 CSV 不納入版本控制；執行 `analyze` 即可產生。WAV、PNG 與精簡測試紀錄已直接提交，不必先執行程式才看得到結果。

## 2. 取樣率與截止頻率推導

### 2.1 升降取樣倍率

有理數取樣率轉換滿足

$$
F_{s,\mathrm{out}}=\frac{L}{M}F_{s,\mathrm{in}}.
$$

因此

$$
\frac{L}{M}=\frac{8000}{44100}=\frac{80}{441},\qquad L=80,\quad M=441.
$$

插入零值後的中間取樣率為

$$
F_{s,h}=L F_{s,\mathrm{in}}=80\times44100=3\,528\,000\ \mathrm{Hz}.
$$

先升取樣，再低通濾波，最後降取樣。兩個聲道使用相同係數，各自計算，沒有混成單聲道。

### 2.2 為什麼截止頻率是 $\pi/441$？

以下的數位角頻率都以**中間取樣率 3.528 MHz** 正規化：

- 插零使原輸入的基本頻帶壓縮到 $|\omega|\leq\pi/L$，低通需要抑制頻譜影像。
- 每 $M$ 點保留一點前，必須限制在 $|\omega|\leq\pi/M$，才符合降取樣的理想防混疊條件。

同時滿足兩者，理想截止頻率應取

$$
\omega_c=\min\left(\frac{\pi}{L},\frac{\pi}{M}\right)
=\frac{\pi}{441}\approx0.00712379\ \mathrm{rad/sample}.
$$

換算回實際頻率：

$$
f_c=\frac{\omega_c}{2\pi}F_{s,h}
=\frac{3\,528\,000}{882}=4000\ \mathrm{Hz}.
$$

這也是 8 kHz 輸出的 Nyquist 頻率。不能拿 $\pi/441$ 再乘原本的 44.1 kHz 來換算，因為濾波器位於升取樣之後。

### 2.3 為什麼低通濾波器的增益是 $L$？

插零序列定義為

$$
u[n]=\begin{cases}
x[n/L],&n\equiv0\pmod L,\\
0,&\text{otherwise}.
\end{cases}
$$

以常數輸入 $x[n]=A$ 為例，每 $L$ 個高取樣率樣本只有一個值是 $A$，其平均變成 $A/L$。要讓內插後的低頻幅度回到 $A$，理想低通通帶需要增益 $L=80$。這是在補償插零，不是將最後的音量放大 80 倍。

有限長度的濾波器會有微小相位分支增益差異，因此即使總係數和為 80，也不代表每一個常數輸出樣本完全相同；第 7 節有量測此誤差。

## 3. 1025 點 FIR 設計與 LCCDE

採用 Hamming window：

$$
w[n]=0.54-0.46\cos\left(\frac{2\pi n}{P-1}\right),\quad 0\leq n\leq1024.
$$

對稱中心 $D=(P-1)/2=512$，先計算題目給的單位增益原型

$$
g[n]=\begin{cases}
\dfrac{\sin[\omega_c(n-D)]}{\pi(n-D)}w[n],&n\neq D,\\
\dfrac{\omega_c}{\pi}w[D],&n=D.
\end{cases}
$$

中心點以極限值處理，避免 $0/0$。有限長截斷後，原型係數和不恰好是 1，本次為

$$
S=\sum_{n=0}^{1024}g[n]=0.907666310758.
$$

因此實作採用 DC 正規化：

$$
h[n]=\frac{L}{S}g[n],\qquad \sum_{n=0}^{1024}h[n]=80.
$$

其中比例常數 $L/S=88.1381175568$。這比直接取 $80g[n]$ 多了一個有限長濾波器的 DC 修正；直接乘 80 的 DC 增益約為 72.6133。本修正只縮放整條響應，保留指定的截止設計值、Hamming window 和 1025 點長度。

FIR 的線性常係數差分方程式（LCCDE）為

$$
v[n]=\sum_{k=0}^{1024}h[k]u[n-k]
=h[0]u[n]+h[1]u[n-1]+\cdots+h[1024]u[n-1024].
$$

初始狀態為零，輸入範圍外視為零。沒有回授項，所以它是 FIR；其系統函數為

$$
H(z)=\sum_{k=0}^{1024}h[k]z^{-k}.
$$

由於 $h[k]=h[1024-k]$，具有線性相位，群延遲為中間取樣率的 512 點：

$$
\tau=\frac{512}{3\,528\,000}\approx0.145125\ \mathrm{ms}
=\frac{512}{441}\text{ 個輸出取樣間隔}.
$$

![FIR impulse response](figures/impulse_response.png)

## 4. 多相觀點與略過零值運算

降取樣後

$$
y[m]=v[mM]=\sum_{k=0}^{1024}h[k]u[mM-k].
$$

u[mM-k]`$ 才可能非零。定義

$$
p_m=(mM)\bmod L,\qquad q_m=\left\lfloor\frac{mM}{L}\right\rfloor.
$$

令 $k=p_m+rL$，則

```math
y[m]=\sum_{r=0}^{\left\lfloor (P-1-p_m)/L \right\rfloor} h[p_m+rL]x[q_m-r].
```

這等同於選用第 $p_m$ 個多相分支 $e_{p_m}[r]=h[p_m+rL]$。程式的 `convert()` 正是這個式子，不需要配置長度為原音訊 80 倍的插零陣列，也不必計算最後會被丟掉的高取樣率輸出。

| 計算方式 | 每個輸出樣本、每聲道的乘加量 |
|---|---:|
| 每個高取樣率時刻做 1025 點 FIR，最後才降取樣 | 約 $441\times1025=452025$ |
| 只算保留的輸出時刻，但仍包含零值項 | 1025 |
| 只累加非零輸入對應的多相項 | 12 或 13，長期平均 $1025/80=12.8125$ |

這是運算次數比較，不是實測執行時間倍數。自動測試另外建立明確插零陣列，在每個高取樣率時刻完整卷積後才降取樣，以獨立流程驗證最佳化程式。

### 輸出長度與邊界

對 $N$ 個輸入 frame，輸出使用

$$
N_y=\left\lceil\frac{NL}{M}\right\rceil.
$$

保留因果延遲，不做時間平移，也不額外附加完整卷積尾巴，因此最後一小段 FIR 尾端會在輸出時長邊界截斷。非整數時長的差異小於一個輸出取樣間隔。此次 4 秒音訊正好得到 32000 個輸出 frame。

## 5. 頻率響應與有限長度限制

`analyze` 模式直接由 C 計算

$$
H(e^{j\omega})=\sum_{k=0}^{1024}h[k]e^{-j\omega k}.
$$

圖同時呈現整個 $0\leq\omega\leq\pi$、音頻範圍的線性增益，以及相對於 DC 的 dB 值，避免只看全頻軸時看不清楚極窄的低通區域。

![Magnitude response](figures/filter_response.png)

DC 增益為 80，係數對稱且高頻受到抑制，符合低通 FIR 的結構。不過 **4000 Hz 是理想原型的設計截止值，不是此有限長 FIR 的精確 −3 dB 點，也不是從此頻率起完全歸零**。此處實際響應為 $|H(4000\,\mathrm{Hz})|=44.16846$，相對 DC 為 −5.15955 dB。

題目指定 $P=1025$，而中間取樣率高達 3.528 MHz，對應的實際過渡頻帶很寬。3000 Hz 已有約 2.83 dB 衰減，4500 Hz 只被衰減約 6.63 dB，因此不能宣稱「4 kHz 以上全部消除」或「完全沒有混疊」。

單頻實驗以 C 產生一秒輸入，左右聲道分別為正弦、餘弦，轉換後捨去前後各 0.1 秒，再以正交投影量測幅度。以下是量化成 PCM 前的雙精度轉換結果；音樂檔案分析則使用實際 PCM WAV。

| 輸入頻率 | 輸出頻率或混疊位置 | 理論增益 $\lvert H(f)\rvert/80$ | 實測增益 | 實測相對增益 |
|---:|---:|---:|---:|---:|
| 500 Hz | 500 Hz | 0.991255 | 0.991253 | −0.0763 dB |
| 1000 Hz | 1000 Hz | 0.965392 | 0.965393 | −0.3059 dB |
| 3000 Hz | 3000 Hz | 0.721921 | 0.721911 | −2.8303 dB |
| 4500 Hz | 3500 Hz | 0.465895 | 0.465882 | −6.6345 dB |
| 6000 Hz | 2000 Hz | 0.235283 | 0.235282 | −12.5682 dB |
| 10000 Hz | 2000 Hz | 0.001264 | 0.001285 | −57.8191 dB |

理論欄只取原頻率的主成分 $H(f)/80$；有限 FIR 未完全消除升取樣影像，故實測可有小幅偏差。表中 4500、6000 Hz 的例子直接顯示殘留混疊。完整數字見 [tone_test.csv](results/tone_test.csv)。

![Tone validation](figures/tone_validation.png)

如果要改善接近 4 kHz 的抗混疊能力，可另設較長濾波器、保留通帶／阻帶間隔，或設計多級轉換；本次主結果維持題目指定的 $P=1025$，未偷偷增加長度。

## 6. 雙聲道音樂結果與 spectrogram

輸入為 `demo` 模式產生的原創合成旋律，每個音符 0.5 秒，共 8 個音符、4 秒。旋律 MIDI 音高依序為 60、64、67、71、69、65、62、60，加入 16 個諧波、包絡、左右聲道不同的和聲／低音與相位。這是一段可重現的合成音樂，不是商業歌曲或外部錄音。

| 項目 | input.wav | output.wav |
|---|---:|---:|
| 取樣率 | 44100 Hz | 8000 Hz |
| 聲道 | 2 | 2 |
| PCM 位元數 | 16 | 16 |
| frame 數 | 176400 | 32000 |
| 時長 | 4 s | 4 s |
| 左聲道 peak | 0.274078 | 0.271057 |
| 右聲道 peak | 0.322113 | 0.318756 |
| 左聲道 RMS | 0.108626 | 0.107382 |
| 右聲道 RMS | 0.108621 | 0.107209 |

振幅以 full scale 正規化。轉換時先以 double 計算，最後四捨五入為 signed PCM16；若超界才飽和限制並計數。本次輸入與輸出均 **0 個削波樣本**，未使用額外的音量正規化掩蓋增益錯誤。

下載 [input.wav](input.wav) 與 [output.wav](output.wav) 後可使用一般 WAV 播放器開啟。已驗證標準 RIFF/PCM 標頭、實際樣本資料及 Windows `System.Media.SoundPlayer.Load()` 載入成功；這是檔案與解碼相容性檢查，不代表已進行主觀聽感評分。

![Stereo waveforms](figures/waveforms.png)

### 時頻分析設定

| 項目 | 輸入 | 輸出 |
|---|---:|---:|
| STFT 點數 | 1024 | 256 |
| Hann 視窗長度 | 約 23.22 ms | 32 ms |
| Hop size | 882 點（20 ms） | 160 點（20 ms） |
| FFT bin 間隔 | 約 43.07 Hz | 31.25 Hz |

STFT 使用另外的 Hann 分析窗，與 FIR 設計用的 Hamming window 用途不同。C 實作 radix-2 FFT，單邊振幅除以視窗係數和，除了 DC 與 Nyquist 以外乘 2，轉成 dBFS；最小值設為 −120 dBFS。圖中共用 −100 至 −10 dBFS 色階，時間標在分析窗中心，尾端不足長度補零。

![Stereo spectrograms](figures/spectrograms.png)

輸出旋律的基本頻率與節奏保留，頻帶上限改為 4 kHz。輸入圖顯示到 12 kHz（輸入 Nyquist 實為 22.05 kHz），輸出圖顯示到 4 kHz；左右圖的頻率軸範圍不同。部分高頻諧波衰減後仍會折回輸出頻帶，不能只憑輸出圖沒有 4 kHz 以上的軸，就判定不存在混疊。兩邊 STFT 視窗長度亦不完全相同，不宜直接把每條線的寬度當成濾波器差異。

## 7. 自動驗證

本次在 Windows 使用 MSVC 19.41、C11、`/O2 /W4` 編譯，無編譯警告。繪圖環境：Python 3.13、NumPy 2.2.0、Matplotlib 3.10.0。驗證紀錄見 [selftest.txt](results/selftest.txt)。

| 檢查 | 結果 |
|---|---|
| 係數對稱、DC 增益 80 | 通過 |
| 輸出長度與短輸入的向上取整 | 通過 |
| 多相計算 vs 明確插零＋完整卷積＋降取樣 | 兩聲道最大絕對誤差 0 |
| 全零訊號 | 精確維持零 |
| 左聲道 impulse、右聲道無輸入 | 正確 impulse 響應、右聲道不洩漏 |
| 常數輸入 0.25 | 穩態最大偏差 0.000394210（有限長度各相位分支的漣波） |
| C FFT vs 獨立直接 DFT | 誤差小於 $10^{-11}$ |
| 6 組雙聲道單頻幅度，包含混疊 | 全部符合預設誤差容許值 |
| PCM16 端點與檔案讀寫 | 無誤差往返 |
| 含奇數長度 JUNK metadata 的 WAV | 正常跳過並讀取 |
| 截斷或長度不符的 RIFF | 正確拒絕 |

讀檔採用 RIFF chunk 解析，不假定 `data` 一定在第 44 byte。支援一般 PCM format 1、雙聲道、16 bit；轉換模式另外要求 44100 Hz。MP3、浮點 WAV、24-bit PCM、WAVE_FORMAT_EXTENSIBLE 不在本作業讀檔器的支援範圍。

## 8. 重新執行

先將 repository 下載或 clone 到本機，再進入內層 `hw3/` 資料夾。GitHub 網頁的 **Code → Download ZIP** 可一次下載全部程式、音訊與圖表。

### Windows：Visual Studio C 編譯器

開啟 **x64 Native Tools Command Prompt for VS 2022**，進入內層 `hw3` 後執行：

```bat
build_msvc.cmd
python -m pip install -r requirements.txt
run_demo.cmd
```

`run_demo.cmd` 會保留已存在的 `input.wav`，依序測試、轉換、產生分析 CSV 並畫圖。只有找不到 `input.wav` 時才產生預設旋律。中途失敗會停止。

### GCC／MinGW

```sh
gcc -std=c11 -O2 -Wall -Wextra -Wpedantic hw3.c -lm -o hw3
mkdir -p results
./hw3 selftest results
./hw3 convert input.wav output.wav
./hw3 analyze input.wav output.wav results
python3 -m pip install -r requirements.txt
python3 plot_results.py
```

Windows MinGW 請將輸出命名為 `hw3.exe`，建立 `results` 資料夾後也可執行 `run_demo.cmd`。此版本實際驗證使用 MSVC；GCC 指令提供可攜的 C11 建置方式，未在本次 Windows 環境成功執行 GCC。

Linux/macOS 有 `make` 時，完成 Python 依賴安裝後可使用：

```sh
make plots
```

如要**重新產生預設旋律**（會覆寫指定輸入檔），執行：

```sh
./hw3 demo input.wav
```

如要換成自己的音樂，先準備 44.1 kHz／16-bit PCM／雙聲道 `input.wav`，再執行 convert、analyze 與繪圖。無須修改 $L,M,P$；更換音訊後應以新結果更新報告中的數字。圖表時長依輸入資料顯示。

## 9. 作業要求對照

| 題目要求 | 本作業對應 |
|---|---|
| 44.1 kHz stereo PCM16 輸入音樂 | `input.wav`，C 生成雙聲道旋律 |
| 8 kHz stereo PCM16 輸出 | `output.wav`，32000 frames／4 s |
| 升取樣、FIR、降取樣 | 第 2–4 節與 `convert()` |
| 推導截止頻率及增益 | $\omega_c=\pi/441$、$f_c=4000$ Hz、$L=80$ 與 DC 修正 |
| 視窗法、$P=1025$ | `design()`，Hamming window，1025 個係數 |
| 除繪圖外均用 C | 單一 `hw3.c` 包含全部訊號運算與測試 |
| 繪製幅度響應 | `figures/filter_response.png` |
| 觀察 spectrogram | `figures/spectrograms.png`，左右聲道輸入／輸出 |
| WAV 可由播放器開啟 | 標準 RIFF PCM16，已通過 Windows 解碼載入 |
| 選做多相說明 | 第 4 節及與完整卷積的等價驗證 |
| repo 內 `hw3/` 與 README | 本資料夾及根目錄 README |

LMS 仍需登錄 repo URL 與最終 commit SHA。截止時間依今年課程 README：2026/12/10 18:00。

## 10. 參考資料

1. 課程 [HW3 README](https://github.com/cychiang-ntpu/dsp2026/blob/master/assignments/hw3_sampling_rate_lccde/README.md) 與該資料夾題目投影片。
2. 題目引用之 Oppenheim & Schafer：Fig. 4.29 有理數取樣率轉換結構、Ch. 7.5 視窗法 FIR 設計。
