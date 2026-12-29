#include <juce_audio_utils/juce_audio_utils.h>
#include <juce_dsp/juce_dsp.h>
#include <BinaryData.h>
using namespace juce;
static const char* noteIds[12] = {"C","Cs","D","Ds","E","F","Fs","G","Gs","A","As","B"};

static AudioProcessorValueTreeState::ParameterLayout layout()
{
    AudioProcessorValueTreeState::ParameterLayout l;
    // posicion de la perilla 0..1; ganancia = sin(pos * pi/2): centro = -3 dB, minimo = -inf
    l.add (std::make_unique<AudioParameterFloat> (ParameterID{"atc",1}, "Atenuador", NormalisableRange<float> (0.f, 1.f), 1.f,
           AudioParameterFloatAttributes().withStringFromValueFunction ([](float v, int) {
               return v <= 0.f ? String ("-inf dB") : String (Decibels::gainToDecibels (std::sin (v * MathConstants<float>::halfPi), -120.f), 1) + " dB"; })));
    l.add (std::make_unique<AudioParameterFloat> (ParameterID{"exc",1}, "Excitador", 0.f, 100.f, 0.f));
    l.add (std::make_unique<AudioParameterFloat> (ParameterID{"mix",1}, "Mix", 0.f, 100.f, 100.f));
    l.add (std::make_unique<AudioParameterBool> (ParameterID{"bypass",1}, "Bypass", false));
    for (auto* n : noteIds) l.add (std::make_unique<AudioParameterBool> (ParameterID{n,1}, String ("Nota ") + String (n).replace ("s","#"), false));
    return l;
}

// STFT que separa la señal en notas seleccionadas y no seleccionadas
struct Splitter
{
    int n = 0, hop = 0, pos = 0, count = 0; double sr = 48000;
    std::unique_ptr<dsp::FFT> fft;
    std::vector<float> in, outS, outU, win, X, S, U, mag, mask;
    std::vector<int> pc;
    void prepare (double rate)
    {
        sr = rate; const int order = rate <= 50000 ? 13 : rate <= 100000 ? 14 : 15;
        n = 1 << order; hop = n / 4; fft = std::make_unique<dsp::FFT> (order);
        for (auto* v : { &in, &outS, &outU, &win }) v->assign ((size_t) n, 0.f);
        for (auto* v : { &X, &S, &U }) v->assign ((size_t) n * 2, 0.f);
        mag.assign ((size_t) n / 2 + 1, 0.f); mask = mag; pc.assign (mag.size(), 0);
        for (int i = 0; i < n; ++i) win[(size_t) i] = 0.5f - 0.5f * std::cos (MathConstants<float>::twoPi * (float) i / (float) n);
        pos = count = 0;
    }
    void push (float x, const bool* sel, float& s, float& u)
    {
        s = outS[(size_t) pos]; u = outU[(size_t) pos]; outS[(size_t) pos] = outU[(size_t) pos] = 0.f;
        in[(size_t) pos] = x; pos = (pos + 1) % n;
        if (++count == hop) { count = 0; frame (sel); }
    }
    void frame (const bool* sel)
    {
        const int half = n / 2;
        std::fill (X.begin(), X.end(), 0.f);
        for (int i = 0; i < n; ++i) X[(size_t) i] = in[(size_t) ((pos + i) % n)] * win[(size_t) i];
        fft->performRealOnlyForwardTransform (X.data(), true);
        for (int k = 0; k <= half; ++k) mag[(size_t) k] = std::hypot (X[2*(size_t) k], X[2*(size_t) k+1]);
        // cada bin toma la nota del pico espectral mas cercano (mas preciso en graves)
        int prevPeak = -1; float prevF = 0; int filled = 0;
        auto noteOf = [] (float f) { return f < 20.f ? -1 : ((int) std::lround (69.0 + 12.0 * std::log2 (f / 440.0))) % 12; };
        // solo los bins pegados al pico heredan su nota; el resto usa su propia frecuencia
        auto binNote = [&] (int bin, int peak, float f) { return noteOf (std::abs (bin - peak) <= 3 ? f : (float) (bin * sr / n)); };
        for (int k = 2; k < half - 1; ++k)
        {
            const float m = mag[(size_t) k];
            if (! (m > mag[(size_t) k-1] && m >= mag[(size_t) k+1] && m > mag[(size_t) k-2] && m >= mag[(size_t) k+2])) continue;
            const float a = std::log (mag[(size_t) k-1] + 1e-12f), b = std::log (m + 1e-12f), c = std::log (mag[(size_t) k+1] + 1e-12f);
            const float den = a - 2*b + c, d = den != 0.f ? 0.5f * (a - c) / den : 0.f;
            const float f = (float) ((k + d) * sr / n);
            const int mid = prevPeak < 0 ? 0 : (prevPeak + k) / 2 + 1;
            for (; filled < mid; ++filled) pc[(size_t) filled] = binNote (filled, prevPeak < 0 ? -9 : prevPeak, prevF);
            prevPeak = k; prevF = f;
        }
        for (; filled <= half; ++filled) pc[(size_t) filled] = binNote (filled, prevPeak < 0 ? -9 : prevPeak, prevF);
        std::fill (S.begin(), S.end(), 0.f); std::fill (U.begin(), U.end(), 0.f);
        for (int k = 0; k <= half; ++k)
        {
            const int p = pc[(size_t) k];
            const float target = p >= 0 && sel[p] ? 1.f : 0.f;
            auto& g = mask[(size_t) k]; g += 0.5f * (target - g);
            for (int j = 2*k; j < 2*k+2; ++j) { S[(size_t) j] = X[(size_t) j] * g; U[(size_t) j] = X[(size_t) j] - S[(size_t) j]; }
        }
        fft->performRealOnlyInverseTransform (S.data());
        fft->performRealOnlyInverseTransform (U.data());
        for (int i = 0; i < n; ++i)
        {
            const size_t o = (size_t) ((pos + i) % n); const float w = win[(size_t) i] / 1.5f;
            outS[o] += S[(size_t) i] * w; outU[o] += U[(size_t) i] * w;
        }
    }
};

struct Feetjob : AudioProcessor
{
    AudioProcessorValueTreeState apvts { *this, nullptr, "FEETJOB", layout() };
    Splitter split[2];
    std::unique_ptr<dsp::Oversampling<float>> os;
    dsp::DelayLine<float, dsp::DelayLineInterpolationTypes::None> dryDelay { 1 << 16 }, unselDelay { 1 << 14 };
    AudioBuffer<float> sel, unsel, dry;
    SmoothedValue<float> att, exc, mix, byp;
    float pkDry = 0.f, pkWet = 0.f, pkRel = 0.999f;
    float powDry = 0.f, powWet = 0.f, comp = 1.f, envK = 0.f, compK = 0.f;
    float dcX[2] {}, dcY[2] {}, dcR = 0.999f;
    int maxBlock = 0;

    Feetjob() : AudioProcessor (BusesProperties().withInput ("In", AudioChannelSet::stereo()).withOutput ("Out", AudioChannelSet::stereo())) {}

    void prepareToPlay (double rate, int block) override
    {
        maxBlock = jmax (1, block);
        for (auto& s : split) s.prepare (rate);
        os = std::make_unique<dsp::Oversampling<float>> (2, 2, dsp::Oversampling<float>::filterHalfBandFIREquiripple, true, true);
        os->initProcessing ((size_t) maxBlock);
        const int osLat = roundToInt (os->getLatencyInSamples()), total = split[0].n + osLat;
        const dsp::ProcessSpec spec { rate, (uint32) maxBlock, 2 };
        dryDelay.prepare (spec); unselDelay.prepare (spec);
        dryDelay.setDelay ((float) total); unselDelay.setDelay ((float) osLat);
        for (auto* b : { &sel, &unsel, &dry }) b->setSize (2, maxBlock);
        for (auto* s : { &att, &exc, &mix, &byp }) s->reset (rate, 0.03);
        powDry = powWet = 0.f; comp = 1.f;
        pkDry = pkWet = 0.f; pkRel = std::exp (-1.f / (0.5f * (float) rate));
        envK = 1.f - std::exp (-1.f / (0.3f * (float) rate)); compK = 1.f - std::exp (-1.f / (0.05f * (float) rate));
        dcR = 1.f - (float) (MathConstants<double>::twoPi * 10.0 / rate);
        dcX[0] = dcX[1] = dcY[0] = dcY[1] = 0.f;
        setLatencySamples (total);
    }
    void releaseResources() override {}
    bool isBusesLayoutSupported (const BusesLayout& l) const override
    {
        auto o = l.getMainOutputChannelSet();
        return o == l.getMainInputChannelSet() && (o == AudioChannelSet::mono() || o == AudioChannelSet::stereo());
    }
    AudioProcessorParameter* getBypassParameter() const override { return apvts.getParameter ("bypass"); }
    float val (const char* id) const { return apvts.getRawParameterValue (id)->load(); }

    void processBlock (AudioBuffer<float>& buf, MidiBuffer&) override
    {
        ScopedNoDenormals nd;
        bool notes[12]; bool any = false;
        for (int i = 0; i < 12; ++i) { notes[i] = val (noteIds[i]) > 0.5f; any = any || notes[i]; }
        const float a = val ("atc");
        // sin ninguna nota activa no se atenua: la señal nunca se silencia sola
        att.setTargetValue (! any ? 1.f : std::sin (a * MathConstants<float>::halfPi));
        exc.setTargetValue (val ("exc") / 100.f);
        mix.setTargetValue (val ("mix") / 100.f);
        byp.setTargetValue (val ("bypass") > 0.5f ? 1.f : 0.f);
        for (int start = 0; start < buf.getNumSamples(); start += maxBlock)
            chunk (buf, start, jmin (maxBlock, buf.getNumSamples() - start), notes);
    }
    void chunk (AudioBuffer<float>& buf, int start, int len, const bool* notes)
    {
        const int ch = jmin (2, buf.getNumChannels());
        sel.clear(); unsel.clear();
        for (int c = 0; c < ch; ++c)
            for (int i = 0; i < len; ++i)
            {
                const float x = buf.getSample (c, start + i); float s, u;
                split[c].push (x, notes, s, u);
                sel.setSample (c, i, s);
                unselDelay.pushSample (c, u); unsel.setSample (c, i, unselDelay.popSample (c));
                dryDelay.pushSample (c, x); dry.setSample (c, i, dryDelay.popSample (c));
            }
        // saturacion asimetrica calida, 4x oversampling, sin subir el volumen
        auto block = dsp::AudioBlock<float> (sel).getSubBlock (0, (size_t) len);
        auto up = os->processSamplesUp (block);
        const float e0 = exc.getCurrentValue(), e1 = exc.skip (len);
        const float bias = 0.2f, t = std::tanh (bias);
        for (size_t c = 0; c < up.getNumChannels(); ++c)
        {
            auto* d = up.getChannelPointer (c);
            for (size_t i = 0; i < up.getNumSamples(); ++i)
            {
                const float e = e0 + (e1 - e0) * (float) i / (float) up.getNumSamples();
                const float drive = 1.f + 5.f * e;
                const float sat = (std::tanh (drive * d[i] + bias) - t) / (drive * (1.f - t * t));
                d[i] += e * (sat - d[i]);
            }
        }
        os->processSamplesDown (block);
        for (int i = 0; i < len; ++i)
        {
            const float g = att.getNextValue(), m = mix.getNextValue(), b = byp.getNextValue();
            float wet[2] {}, d[2] {}, ed = 0.f, ew = 0.f;
            for (int c = 0; c < ch; ++c)
            {
                const float s = sel.getSample (c, i);
                dcY[c] = s - dcX[c] + dcR * dcY[c]; dcX[c] = s;
                wet[c] = dcY[c] + g * unsel.getSample (c, i); d[c] = dry.getSample (c, i);
                ed += d[c] * d[c]; ew += wet[c] * wet[c];
            }
            // compensacion: iguala el nivel promedio de la señal procesada al original
            powDry += envK * (ed - powDry); powWet += envK * (ew - powWet);
            if (powDry > 1.0e-6f) // en silencio se conserva la ultima ganancia
                comp += compK * (jlimit (0.25f, 15.85f, std::sqrt (powDry / (powWet + 1.0e-12f))) - comp);
            // la ganancia nunca deja que un pico supere los picos del original (evita el clipeo)
            pkDry = jmax (std::abs (d[0]), std::abs (d[1]), pkDry * pkRel);
            pkWet = jmax (std::abs (wet[0]), std::abs (wet[1]), pkWet * pkRel);
            const float gain = pkWet > 1.0e-9f ? jmin (comp, pkDry / pkWet) : comp;
            for (int c = 0; c < ch; ++c)
            {
                const float processed = d[c] + m * (wet[c] * gain - d[c]);
                buf.setSample (c, start + i, processed + b * (d[c] - processed));
            }
        }
    }
    AudioProcessorEditor* createEditor() override;
    bool hasEditor() const override { return true; }
    const String getName() const override { return "FEETJOB"; }
    bool acceptsMidi() const override { return false; }
    bool producesMidi() const override { return false; }
    double getTailLengthSeconds() const override { return 0.4; }
    int getNumPrograms() override { return 1; }
    int getCurrentProgram() override { return 0; }
    void setCurrentProgram (int) override {}
    const String getProgramName (int) override { return {}; }
    void changeProgramName (int, const String&) override {}
    void getStateInformation (MemoryBlock& m) override { if (auto x = apvts.copyState().createXml()) copyXmlToBinary (*x, m); }
    void setStateInformation (const void* d, int s) override
    {
        if (auto x = getXmlFromBinary (d, s)) if (x->hasTagName ("FEETJOB")) apvts.replaceState (ValueTree::fromXml (*x));
    }
};

static const char* roots[12] = {"C","C#","D","D#","E","F","F#","G","G#","A","A#","B"};
struct Scale { const char* name; int bits; };
static int mk (std::initializer_list<int> l) { int b = 0; for (int i : l) b |= 1 << i; return b; }
static const Scale scales[] = {
    {"Mayor", mk({0,2,4,5,7,9,11})}, {"Menor natural", mk({0,2,3,5,7,8,10})}, {"Menor armonica", mk({0,2,3,5,7,8,11})},
    {"Menor melodica", mk({0,2,3,5,7,9,11})}, {"Pentatonica mayor", mk({0,2,4,7,9})}, {"Pentatonica menor", mk({0,3,5,7,10})},
    {"Blues", mk({0,3,5,6,7,10})}, {"Dorica", mk({0,2,3,5,7,9,10})}, {"Frigia", mk({0,1,3,5,7,8,10})},
    {"Lidia", mk({0,2,4,6,7,9,11})}, {"Mixolidia", mk({0,2,4,5,7,9,10})}, {"Locria", mk({0,1,3,5,6,8,10})},
    {"Cromatica", 4095} };

// Todo se dibuja en coordenadas de la imagen original (1672 x 941)
struct Panel : Component, ListBoxModel, Timer
{
    Feetjob& p; Image bg, foot, cheese; ListBox list; int drag = 0; float startY = 0, startV = 0;
    Panel (Feetjob& f) : p (f)
    {
        bg = ImageCache::getFromMemory (BinaryData::bg_png, BinaryData::bg_pngSize);
        foot = ImageCache::getFromMemory (BinaryData::foot_png, BinaryData::foot_pngSize);
        cheese = ImageCache::getFromMemory (BinaryData::cheese_png, BinaryData::cheese_pngSize);
        setSize (1672, 941);
        list.setModel (this); list.setRowHeight (48);
        list.setColour (ListBox::backgroundColourId, Colour (0xf2220a4a));
        list.setColour (ListBox::outlineColourId, Colour (0xffa66bff)); list.setOutlineThickness (3);
        list.setBounds (658, 284, 350, 640); addChildComponent (list);
        startTimerHz (30);
    }
    void timerCallback() override { repaint(); }
    int getNumRows() override { return 12 * numElementsInArray (scales); }
    void paintListBoxItem (int row, Graphics& g, int w, int h, bool selected) override
    {
        if (selected || row == (int) p.apvts.state.getProperty ("scale", -1)) g.fillAll (Colour (0xff7b35d9));
        g.setColour (Colours::white); g.setFont (FontOptions (28.f, Font::bold));
        g.drawText (String (roots[row % 12]) + " " + scales[row / 12].name, 18, 0, w - 18, h, Justification::centredLeft);
    }
    void listBoxItemClicked (int row, const MouseEvent&) override
    {
        const int root = row % 12, bits = scales[row / 12].bits;
        for (int i = 0; i < 12; ++i) set (noteIds[i], ((bits >> ((i - root + 12) % 12)) & 1) ? 1.f : 0.f);
        p.apvts.state.setProperty ("scale", row, nullptr); list.setVisible (false);
    }
    RangedAudioParameter* par (const char* id) { return p.apvts.getParameter (id); }
    void set (const char* id, float norm) { auto* r = par (id); r->beginChangeGesture(); r->setValueNotifyingHost (norm); r->endChangeGesture(); }

    static Path poly (std::initializer_list<float> v)
    {
        Path q; auto it = v.begin(); float x = *it++, y = *it++; q.startNewSubPath (x, y);
        while (it != v.end()) { x = *it++; y = *it++; q.lineTo (x, y); }
        q.closeSubPath(); return q;
    }
    // teclas: 0-7 blancas (la 8a es el DO agudo), 8-13 negras (la ultima es DO# agudo)
    static Path key (int k)
    {
        static const float top[9] = {531,611,691,772,853,934,1013,1086,1160}, bot[9] = {503,595,683,771,858,945,1035,1119,1200};
        static const float b[6][8] = { {590,323, 625,323, 618,440, 573,440}, {677,323, 711,323, 708,440, 667,440},
            {827,323, 860,323, 870,440, 829,440}, {911,323, 949,323, 961,440, 918,440},
            {998,323, 1037,323, 1053,440, 1009,440}, {1100,323, 1137,323, 1160,440, 1115,440} };
        if (k < 8) return poly ({top[k]+2,333, top[k+1]-2,333, bot[k+1]-2,521, bot[k]+2,521});
        auto* q = b[k-8]; return poly ({q[0],q[1],q[2],q[3],q[4],q[5],q[6],q[7]});
    }
    static int noteOfKey (int k) { static const int n[14] = {0,2,4,5,7,9,11,0, 1,3,6,8,10,1}; return n[k]; }

    void knob (Graphics& g, Point<float> c, float r, float v)
    {
        Graphics::ScopedSaveState s (g); Path q; q.addEllipse (c.x - r, c.y - r, 2*r, 2*r); g.reduceClipRegion (q);
        g.setOpacity (1.0f); g.drawImageTransformed (bg, AffineTransform::rotation ((v - 0.5f) * MathConstants<float>::pi * 1.5f, c.x, c.y));
    }
    void paint (Graphics& g) override
    {
        g.drawImageAt (bg, 0, 0);
        const Colour on (0x9900e676);
        for (int k = 0; k < 8; ++k) if (p.val (noteIds[noteOfKey (k)]) > 0.5f) { g.setColour (on); g.fillPath (key (k)); }
        for (int k = 8; k < 14; ++k)
        {
            { Graphics::ScopedSaveState s (g); Path black = key (k); g.reduceClipRegion (black, AffineTransform::scale (1.12f, 1.02f, black.getBounds().getCentreX(), black.getBounds().getY())); g.setOpacity (1.0f); g.drawImageAt (bg, 0, 0); }
            if (p.val (noteIds[noteOfKey (k)]) > 0.5f) { g.setColour (on); g.fillPath (key (k)); }
        }
        knob (g, {799.f, 708.f}, 95.f, par ("atc")->getValue());
        {
            Graphics::ScopedSaveState s (g); Path face; face.addEllipse (1217.5f - 109.f, 712.5f - 109.f, 218.f, 218.f); g.reduceClipRegion (face);
            g.setOpacity (1.0f);
            g.drawImageTransformed (cheese, AffineTransform::translation (1097.f, 592.f).rotated ((par ("exc")->getValue() - 0.5f) * MathConstants<float>::pi * 1.5f, 1217.5f, 712.5f));
        }
        {
            Graphics::ScopedSaveState s (g);
            g.reduceClipRegion (poly ({1141,778, 1162,787, 1173,803, 1194,806, 1181,815, 1177,838, 1151,838, 1150,797}));
            g.setOpacity (1.0f); g.drawImageAt (bg, 0, 0);
        }
        g.setOpacity (1.0f);
        g.drawImageAt (foot, roundToInt (130.f + 365.f * par ("mix")->getValue() - 45.f), 515);
        Rectangle<float> b (1468, 24, 176, 56);
        if (p.val ("bypass") > 0.5f)
        {
            for (int i = 5; i > 0; --i) { g.setColour (Colour (0xffd9a3ff).withAlpha (0.12f)); g.drawRoundedRectangle (b.expanded (i * 3.f), 28.f, 6.f); }
            g.setColour (Colour (0x55e9c8ff)); g.fillRoundedRectangle (b, 26.f);
            g.setColour (Colours::white); g.drawRoundedRectangle (b, 26.f, 4.f);
        }
        else { g.setColour (Colour (0x80000000)); g.fillRoundedRectangle (b, 26.f); }
    }
    void mouseDown (const MouseEvent& e) override
    {
        auto m = e.position;
        if (list.isVisible()) { list.setVisible (false); return; }
        if (Rectangle<float> (1462, 18, 190, 68).contains (m)) { set ("bypass", p.val ("bypass") > 0.5f ? 0.f : 1.f); return; }
        if (Rectangle<float> (656, 222, 356, 62).contains (m)) { list.updateContent(); list.setVisible (true); list.toFront (false); return; }
        for (int k = 13; k >= 0; --k)
            if (key (k).contains (m))
            {
                const char* id = noteIds[noteOfKey (k)]; set (id, p.val (id) > 0.5f ? 0.f : 1.f);
                p.apvts.state.setProperty ("scale", -1, nullptr); return;
            }
        drag = m.getDistanceFrom ({799.f, 708.f}) < 110 ? 1 : m.getDistanceFrom ({1220.f, 710.f}) < 110 ? 2
             : Rectangle<float> (40, 520, 545, 145).contains (m) ? 3 : 0;
        if (drag == 0) return;
        par (dragId())->beginChangeGesture(); startY = m.y; startV = par (dragId())->getValue(); mouseDrag (e);
    }
    const char* dragId() const { return drag == 1 ? "atc" : drag == 2 ? "exc" : "mix"; }
    void mouseDrag (const MouseEvent& e) override
    {
        if (drag == 0) return;
        const float v = drag == 3 ? (e.position.x - 130.f) / 365.f : startV + (startY - e.position.y) / 300.f;
        par (dragId())->setValueNotifyingHost (jlimit (0.f, 1.f, v));
    }
    void mouseUp (const MouseEvent&) override { if (drag) par (dragId())->endChangeGesture(); drag = 0; }
};

struct Editor : AudioProcessorEditor
{
    Panel panel;
    Editor (Feetjob& p) : AudioProcessorEditor (p), panel (p)
    {
        addAndMakeVisible (panel); panel.setTransform (AffineTransform::scale (0.7f));
        setSize (1170, 659);
    }
};
AudioProcessorEditor* Feetjob::createEditor() { return new Editor (*this); }
AudioProcessor* JUCE_CALLTYPE createPluginFilter() { return new Feetjob(); }
