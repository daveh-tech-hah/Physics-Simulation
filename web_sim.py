Web VPython 3.2

G = 6.67430e-11
k = 8.988e9
E = 1.602176634e-19
proton_mass = 1.67262192595e-27
electron_mass = 9.1093837139e-31
neutron_mass = 1.67492750056e-27
D = 10   # on-screen distance between the objects at the start (screen units, NOT meters)


# ===================== PHYSICS =====================

log10 = Math.log10
isfinite = Number.isFinite
# The callable alias avoids RapydScript inserting an extra constructor call.
make_pattern = window.RegExp
fraction_tail = make_pattern("\\.?0+$", "g")


def escape(text):
    text = text.replaceAll("&", "&amp;")
    text = text.replaceAll("<", "&lt;")
    text = text.replaceAll(">", "&gt;")
    text = text.replaceAll('"', "&quot;")
    return text.replaceAll("'", "&#x27;")


def format_scientific(value, decimals, positive_sign=False):
    sign = "+" if positive_sign and value >= 0 else ""
    if not isfinite(value):
        if value != value:
            return "+nan" if positive_sign else "nan"
        return "-inf" if value < 0 else sign + "inf"
    if value == 0 and 1/value < 0:
        sign = "-"
    parts = value.toExponential(decimals).split("e")
    # JavaScript rounds an exact halfway case up. Python picks the even last digit.
    if "13579".indexOf(parts[0].slice(-1)) >= 0:
        full = value.toExponential(100).split("e")[0].rstrip("0")
        if len(full) == len(parts[0]) + 1 and full.endsWith("5"):
            parts[0] = full.slice(0, -1)
    exponent = parts[1]
    if len(exponent) == 2:
        exponent = exponent[0] + "0" + exponent[1]
    return sign + parts[0] + "e" + exponent


def trim_decimal(text):
    if text.indexOf(".") >= 0:
        return text.replaceAll(fraction_tail, "")
    return text


def format_separation(value):
    if not isfinite(value):
        return format_scientific(value, 3)
    rounded = format_scientific(value, 3)
    parts = rounded.split("e")
    exponent = int(parts[1])
    if exponent < -4 or exponent >= 4:
        return trim_decimal(parts[0]) + "e" + parts[1]
    magnitude = abs(float(rounded))
    fixed = trim_decimal(magnitude.toFixed(3 - exponent))
    return "-" + fixed if parts[0].startsWith("-") else fixed


# Match decimal input in full, including the underscores and Unicode digits Python's float accepts.
digits = "\\p{Nd}+(?:_\\p{Nd}+)*"
decimal_pattern = "[+-]?(?:" + digits + "(?:\\.(?:" + digits + ")?)?|\\." + digits + ")(?:[eE][+-]?" + digits + ")?"
separation_pattern = make_pattern("^\\p{White_Space}*(" + decimal_pattern + ")\\p{White_Space}*$", "u")
decimal_digit = make_pattern("\\p{Nd}", "u")
non_ascii_digits = make_pattern("(?![0-9])\\p{Nd}", "gu")


def input_validation(text):   # separation in meters from 1e-30 to 1e30, otherwise None
    if text is None:
        return None
    match = separation_pattern.exec(text)
    if match is None:
        return None
    normalized = match[1].replaceAll("_", "")
    foreign = normalized.match(non_ascii_digits)
    if foreign is not None:
        # Visit each distinct Unicode digit once, even in a very long pasted number.
        translations = {}
        for character in set(foreign):
            code = character.codePointAt(0)
            start = code
            while decimal_digit.test(chr(start - 1)):
                start -= 1
            # Adjacent Unicode decimal digit sets each run from zero to nine.
            translations[character] = str((code - start) % 10)
        normalized = normalized.replaceAll(non_ascii_digits, translations.get.bind(translations))
    value = float(normalized)
    # outside this range r**2 (and force**2 inside mag) overflows or rounds to 0 and the math crashes
    return value if isfinite(value) and value >= 1e-30 and value <= 1e30 else None


def gravitational_force(m1, m2, r, r_hat):
    if r <= 0:
        return vector(0, 0, 0)
    return (G*m1*m2)/r**2 * r_hat

def electric_force(q1, q2, r, r_hat):
    if r <= 0:
        return vector(0, 0, 0)
    return -(k*q1*q2)/r**2 * r_hat

def net_force(gravity, electric):
    return gravity + electric

def force_ratio(gravity, electric):
    return mag(electric)/mag(gravity) if mag(gravity) > 0 else None

def calculate_mass(obj):   # a preset value (like Earth's mass) wins over the particle counts
    if obj["custom"]:
        return obj["custom"][0]
    return obj["proton_count"]*proton_mass + obj["electron_count"]*electron_mass + obj["neutron_count"]*neutron_mass

def calculate_charge(obj):
    if obj["custom"]:
        return obj["custom"][1]
    return (obj["proton_count"] - obj["electron_count"]) * E

def change_particle_count(obj, particle_type, amount):
    if obj[particle_type] + amount >= 0:   # counts can't go negative
        obj[particle_type] += amount
        obj["custom"] = None               # back to counting particles

def properties():
    return [calculate_mass(object1), calculate_mass(object2), calculate_charge(object1), calculate_charge(object2)]

def forces(pos1, pos2):   # gravity and electric force ON object 1 (r_hat points from 1 to 2)
    m1, m2, q1, q2 = properties()
    r = mag(pos2 - pos1)
    r_hat = norm(pos2 - pos1)
    return [gravitational_force(m1, m2, r, r_hat), electric_force(q1, q2, r, r_hat)]

def total_energy():
    m1, m2, q1, q2 = properties()
    r = mag(sim["pos2"] - sim["pos1"])
    if r <= 0:
        return 0.5*m1*mag(sim["vel1"])**2 + 0.5*m2*mag(sim["vel2"])**2
    return 0.5*m1*mag(sim["vel1"])**2 + 0.5*m2*mag(sim["vel2"])**2 - G*m1*m2/r + k*q1*q2/r

def verlet_step(dt):   # velocity Verlet. Newton's 3rd law: force on 2 = -(force on 1)
    m1, m2, q1, q2 = properties()
    if m1 <= 0 or m2 <= 0:   # a particle was removed while running
        sim["running"] = False
        return
    free1 = 0 if anchor_box.checked else 1   # anchored object 1 feels the force but is held in place
    gravity, electric = forces(sim["pos1"], sim["pos2"])
    f1 = net_force(gravity, electric)
    sim["vel1"] = sim["vel1"] + free1*f1/m1*(dt/2)   # half kick
    sim["vel2"] = sim["vel2"] - f1/m2*(dt/2)
    sim["pos1"] = sim["pos1"] + sim["vel1"]*dt       # drift
    sim["pos2"] = sim["pos2"] + sim["vel2"]*dt
    gravity, electric = forces(sim["pos1"], sim["pos2"])
    f1 = net_force(gravity, electric)
    sim["vel1"] = sim["vel1"] + free1*f1/m1*(dt/2)   # half kick
    sim["vel2"] = sim["vel2"] - f1/m2*(dt/2)


# ===================== SETTINGS AND STATE =====================

object1 = {"proton_count": 1, "electron_count": 0, "neutron_count": 0, "custom": None}
object2 = {"proton_count": 1, "electron_count": 0, "neutron_count": 0, "custom": None}

presets = {   # (p, e, n) of each object, (mass, charge, name) that replaces the counts, separation (m), start in orbit?
    "Two protons": [[1, 0, 0], [1, 0, 0], None, None, 1e-10, False],
    "Proton and electron": [[1, 0, 0], [0, 1, 0], None, None, 5.29e-11, True],
    "Earth and Moon": [[0, 0, 0], [0, 0, 0], [5.972e24, 0, "Earth"], [7.342e22, 0, "Moon"], 3.844e8, True],
    "1 kg balls, +1 uC and -1 uC": [[0, 0, 0], [0, 0, 0], [1, 1e-6], [1, -1e-6], 1, False],
}
preset_choices = ["Two protons", "Proton and electron", "Earth and Moon", "1 kg balls, +1 uC and -1 uC", "Custom"]

sim = {"running": False, "separation": 1e-10, "steps": 20, "time": 0, "dt": 1, "scale": 1, "energy_start": 0,
       "dragging": None, "ratio_power": None, "plot_frames": 0, "pos1": vector(0, 0, 0), "pos2": vector(0, 0, 0), "vel1": vector(0, 0, 0),
       "vel2": vector(0, 0, 0)}

def touching():   # closer on screen than the two sphere radii
    return mag(sim["pos2"] - sim["pos1"])*sim["scale"] < balls[0].radius + balls[1].radius

# Graph titles are drawn by CSS (outside the flot canvas), because GlowScript paints canvas titles only once and any
# re-plot (data, axis range, resize) wipes them. Text lives in ::before (title), ::after (x title) and the tick-label
# div's ::before (rotated y title) of #graph0; a <style> wtext holds the rules and is rewritten from here.
def css_str(t):
    t = t.replaceAll("\\", "\\\\")
    t = t.replaceAll('"', '\\"')
    return '"' + t + '"'

ratio_text = {"title": "F_e / F_g vs distance", "x": "separation (m)"}

def set_ratio_text(title, xtitle):
    ratio_text["title"] = title
    ratio_text["x"] = xtitle
    graph_text_css_widget.text = (
        "<style>#graph0::before { content: " + css_str(title) + "; }"
        + "  #graph0::after { content: " + css_str(xtitle) + "; }"
        + "  #graph0 .tickLabels::before { content: " + css_str("F_e / F_g") + "; }</style>"
    )


def restart(pos1=None, pos2=None):   # no positions given = line up on the x axis, center of mass at the origin
    m1, m2, q1, q2 = properties()
    if pos1 is None:
        r = sim["separation"]
        share1 = m2/(m1 + m2) if m1 + m2 > 0 and not anchor_box.checked else 0.5
        pos1 = vector(-r*share1, 0, 0)
        pos2 = vector(r*(1 - share1), 0, 0)
        sim["scale"] = D/r
        scene.center = vector(0, 0, 0)
        scene.range = 0.8*D
        zoom_slider.value = 0
    r_vec = pos2 - pos1
    r = mag(r_vec)
    if r <= 0:   # same spot: fall back to the last good separation
        pos1 = vector(-sim["separation"]/2, 0, 0)
        pos2 = vector(sim["separation"]/2, 0, 0)
        r_vec = pos2 - pos1
        r = mag(r_vec)
    sim["dragging"] = None
    sim["running"] = False
    sim["time"] = 0
    sim["separation"] = r
    sim["pos1"] = pos1
    sim["pos2"] = pos2
    sim["vel1"] = vector(0, 0, 0)
    sim["vel2"] = vector(0, 0, 0)
    sim["dt"] = 1
    gravity, electric = forces(pos1, pos2)
    net = net_force(gravity, electric)
    message.text = ""
    if m1 > 0 and m2 > 0 and mag(net) > 0 and r > 0:
        reduced = m2 if anchor_box.checked else m1*m2/(m1 + m2)   # anchored: only object 2 moves
        sim["dt"] = sqrt(reduced*r/mag(net))/300   # time scale tau = sqrt(mu r / F); one orbit = 2 pi tau
        pull = net.dot(r_vec/r)                    # > 0 means the objects attract
        if orbit_box.checked and pull > 0:         # circular orbit: mu v^2 / r = F
            v = sqrt(pull*r/reduced)
            sideways = vector(-r_vec.y, r_vec.x, 0)/r
            if anchor_box.checked:
                sim["vel2"] = sideways*v
            else:
                sim["vel1"] = -sideways*v*m2/(m1 + m2)   # total momentum 0
                sim["vel2"] = sideways*v*m1/(m1 + m2)
        elif orbit_box.checked:
            message.text = "No attraction, so no orbit: the objects start at rest.\n"
    sim["energy_start"] = total_energy()
    run_look()
    separation_box.text = format_separation(r)
    for ball in balls:
        ball.clear_trail()
    # F_e / F_g vs separation, drawn live: first point at the starting separation, more added as the objects move
    if G*m1*m2 > 0 and q1*q2 != 0:
        ratio = k*abs(q1*q2)/(G*m1*m2)
        sim["ratio_power"] = int(log10(ratio))   # the graph can't draw numbers like 1e36, so plot in units of 10^power
        sim["x_power"] = floor(log10(r))   # tiny separations (1e-10 m) break the axis too, so x is in units of 10^power
        x = r/10**sim["x_power"]
        ratio_graph.ymin = 0
        ratio_graph.ymax = 1.5*ratio/10**sim["ratio_power"]   # a flat line needs a y range to show up
        ratio_graph.xmin = x                                # fixed x range: start separation (left edge) to twice it
        ratio_graph.xmax = 2*x
        ratio_curve.data = [[x, ratio/10**sim["ratio_power"]]]
        set_ratio_text(
            "F_e / F_g vs separation, first 5 s of the run (y in units of 10^" + str(sim["ratio_power"]) + "): "
            + "flat, so the ratio does not depend on distance",
            "separation (in units of 10^" + str(sim["x_power"]) + " m)"
        )
    else:
        sim["ratio_power"] = None
        ratio_curve.data = []
        set_ratio_text("F_e / F_g vs separation: no ratio here (one of the forces is zero)", "separation (m)")
    sim["plot_frames"] = 0   # restart = a fresh graph

def refresh_ui():
    m1, m2, q1, q2 = properties()
    for counter in counters:
        obj = counter[0]
        particle_type = counter[1]
        display = counter[2]
        display.text = "<span style='display:inline-block;width:36px;text-align:center'>" + str(obj[particle_type]) + "</span>"
    masses = [m1, m2]
    charges = [q1, q2]
    objects = [object1, object2]
    for i in range(len(objects)):
        obj = objects[i]
        m = masses[i]
        q = charges[i]
        ball = balls[i]
        name = "Object " + str(i + 1)
        if obj["custom"] and len(obj["custom"]) > 2:   # Earth/Moon get their own names
            name = obj["custom"][2]
        obj["heading"].text = "\n<b>" + name + "</b>     "
        obj["summary"].text = (
            "<span class='note'>Mass: " + format_scientific(m, 3) + " kg | Charge: " + format_scientific(q, 3) + " C"
            + (" (preset)" if obj["custom"] else "") + "</span>"
        )
        ball.radius = 0.25 + 0.35*(m/max(m1, m2))**(1/6) if m > 0 else 0.25   # heavier = bigger (not to scale)
        ball.color = vector(1, 0.3, 0.25) if q > 0 else vector(0.3, 0.55, 1) if q < 0 else vector(0.7, 0.7, 0.7)
        ball.trail_color = ball.color
        ball.glow.color = ball.color
        ball.glow.radius = 1.7*ball.radius
        ball.tag.text = name                                                         # name under the sphere
        ball.charge_tag.text = "neutral" if q == 0 else format_scientific(q, 3, True) + " C"   # charge above it


def apply_preset(name):
    if name in presets:   # "Custom" keeps the current settings
        preset = presets[name]
        sim["separation"] = preset[4]
        orbit_box.checked = preset[5]
        objects = [object1, object2]
        for i in range(len(objects)):
            obj = objects[i]
            counts = preset[i]
            obj["proton_count"] = counts[0]
            obj["electron_count"] = counts[1]
            obj["neutron_count"] = counts[2]
            obj["custom"] = preset[i + 2]
    refresh_ui()
    restart()


# ===================== CALLBACKS =====================

def changed_setting(keep_positions=False):   # any manual change switches the preset menu to "Custom"
    preset_menu.selected = "Custom"
    refresh_ui()
    if keep_positions:
        restart(sim["pos1"], sim["pos2"])
    else:
        restart()

def on_click(b):
    change_particle_count(b.obj, b.particle_type, b.amount)
    # keep the spheres where they are; re-centering on the new center of mass made them jump
    changed_setting(True)

def separation_entered(b):
    value = input_validation(b.text)
    if value is None:
        message.text = "'" + escape(b.text) + "' is not valid. Enter a separation from 1e-30 to 1e30 meters.\n"
        b.text = format_separation(sim["separation"])   # put the last good value back in the box
    else:
        sim["separation"] = value
        changed_setting()

def run_click(b):
    m1, m2, q1, q2 = properties()
    if sim["running"]:
        sim["running"] = False
    elif m1 <= 0 or m2 <= 0:
        message.text = "Both objects need mass > 0 to move (a = F/m).\n"
    elif touching():
        message.text = "The objects are touching. Press Restart or drag them apart first.\n"
    else:
        sim["running"] = True
    run_look()

def run_look():   # Run = light green, Pause = red
    running = sim["running"]
    run_button.text = "Pause" if running else "Run"
    run_button.background = vector(0.85, 0.2, 0.2) if running else vector(0.4, 0.78, 0.4)

def mouse_down(evt):   # evt.pos = where the click happened (scene.mouse asks again later and can miss a fast drag)
    for i in range(len(balls)):
        ball = balls[i]
        if mag(vector(evt.pos.x - ball.pos.x, evt.pos.y - ball.pos.y, 0)) <= ball.radius:
            sim["dragging"] = i
            sim["running"] = False
            run_look()
            return

def mouse_move(evt):
    if sim["dragging"] is None:
        return
    spot = evt.pos/sim["scale"]
    spot.z = 0
    moving = "pos1" if sim["dragging"] == 0 else "pos2"
    other = "pos2" if sim["dragging"] == 0 else "pos1"
    if mag(spot - sim[other])*sim["scale"] > balls[0].radius + balls[1].radius:   # can't drop one on the other
        sim[moving] = spot

def mouse_up(evt):
    if sim["dragging"] is not None:
        sim["dragging"] = None
        restart(sim["pos1"], sim["pos2"])   # new start positions (orbit speed recalculated if ticked)


# ===================== SCREEN =====================

STYLE = """<style>   /* page look only: square, shaded, old-school controls and the number cards */
  body { font-family: 'Segoe UI', system-ui, sans-serif; background: #eef1f6; color: #1d2433; }
  button { background-color: #e4e4e4; border: 1px solid #9a9a9a; border-radius: 0; padding: 3px 12px; margin: 2px;
           cursor: pointer; box-shadow: inset 0 0 0 1px rgba(255,255,255,0.75), 1px 1px 2px rgba(0,0,0,0.35); }
  button:hover { filter: brightness(0.95); }
  button:active { box-shadow: inset 1px 1px 2px rgba(0,0,0,0.35); }
  select, input[type=text] { border: 2px inset #e4e4e4; border-radius: 0; padding: 3px 6px; background: #fff; }
  .lbl { color: #5b6476; margin: 0 6px 0 16px; }
  .card { display: inline-block; background: #fff; border: 1px solid #b9c0cc; border-radius: 0;
          padding: 4px 12px; margin: 8px 8px 8px 0; box-shadow: 2px 2px 3px rgba(0,0,0,0.2); }
  .card small { display: block; color: #6b7385; font-size: 11px; }
  .note { color: #6b7385; font-size: 13px; }
  .glowscript-graph { margin: 60px 0 44px 34px !important; border: 1px solid #b9c0cc; background: #fff;
      box-shadow: 0 0 0 30px #fff, 0 0 0 31px #b9c0cc, 2px 2px 3px 31px rgba(0,0,0,0.2); }
  /* white paper (30px ring) holds the CSS titles; stroke + shadow around it */
  .glowscript-graph::before, .glowscript-graph::after { position: absolute; left: 0; width: 100%; text-align: center;
      font: 13px Arial, sans-serif; color: #000; pointer-events: none; white-space: nowrap; }
  .glowscript-graph::before { top: -22px; }   /* title above the box */
  .glowscript-graph::after { top: 100%; margin-top: 6px; }   /* x title below the box */
  .glowscript-graph .tickLabels::before { position: absolute; left: -26px; top: 0; width: 282px; height: 16px; text-align: center;
      font: 13px Arial, sans-serif; color: #000; white-space: nowrap; transform-origin: 0 0; transform: translate(0, 282px) rotate(-90deg); }
  /* y title, rotated, left of the box */
  /* sliders: thin sunken groove with tick marks and a plain square knob (no colored fill) */
  .ui-slider.ui-slider-horizontal { height: 4px !important; border: 2px inset #e4e4e4 !important; border-radius: 0 !important;
      background: transparent !important; overflow: visible !important; margin-bottom: 6px !important; }
  .ui-slider.ui-slider-horizontal::after { content: ""; position: absolute; left: -1px; right: -1px; top: 9px; height: 4px;
      background: repeating-linear-gradient(90deg, #8a8a8a 0 1px, transparent 1px 10%), linear-gradient(90deg, transparent calc(100% - 1px), #8a8a8a 0); }
  .ui-slider .ui-slider-range { background: transparent !important; border: 0 !important; }
  .ui-slider .ui-slider-handle { width: 12px !important; height: 14px !important; top: -7px !important; margin-left: -7px !important;
      border-radius: 0 !important; border: 1px solid #9a9a9a !important; background: #e4e4e4 !important;
      box-shadow: inset 0 0 0 1px rgba(255,255,255,0.75), 1px 1px 2px rgba(0,0,0,0.4) !important; outline: none !important; cursor: pointer; }
  .ui-slider .ui-slider-handle.ui-state-active { box-shadow: inset 1px 1px 2px rgba(0,0,0,0.35) !important; }
</style>"""

def card(name, value, colour="#1d2433"):   # one live number in a small white box
    return "<span class='card'><small>" + name + "</small><b style='color:" + colour + "'>" + value + "</b></span>"


def speed_changed(s):
    sim["steps"] = int(s.value)


def zoom_changed(s):
    scene.range = 0.8*D/2**s.value


scene = canvas(title="<b>Gravity vs Electromagnetism</b>: two idealized point objects (drag a sphere to move it)\n",
               width=1000, height=480, background=vector(0.03, 0.03, 0.07),
               userzoom=False)   # built-in zoom has no limits, so we use our own zoom slider instead
top = scene.title_anchor   # main controls and live numbers go ABOVE the 3D view
wtext(pos=top, text=STYLE)
graph_text_css_widget = wtext(pos=top, text="")   # filled in by set_ratio_text() (called from restart)
wtext(pos=top, text="<span class='lbl'>Preset</span>")
def on_preset(m):
    apply_preset(m.selected)
def on_restart(w):
    restart()
preset_menu = menu(pos=top, choices=preset_choices, bind=on_preset)
wtext(pos=top, text="  ")
run_button = button(pos=top, text="Run", bind=run_click, color=color.white)
run_look()
button(pos=top, text="Restart", bind=on_restart)
wtext(pos=top, text="<span class='lbl'>Speed</span>")
speed_slider = slider(pos=top, min=1, max=200, step=1, value=20, length=140, bind=speed_changed)
wtext(pos=top, text="<span class='lbl'>Zoom</span>")   # slider -2..2 = zoom 1/4x .. 4x (each step of 1 doubles it)
zoom_slider = slider(pos=top, min=-2, max=2, step=0.05, value=0, length=120, bind=zoom_changed)
wtext(pos=top, text="\n<span class='lbl'>Separation (m)</span>")
separation_box = winput(pos=top, type="string", width=100, bind=separation_entered)
wtext(pos=top, text="   ")
orbit_box = checkbox(pos=top, text="Start in orbit   ", bind=on_restart)
anchor_box = checkbox(pos=top, text="Anchor object 1", bind=on_restart)
readout = wtext(pos=top, text="")
message = wtext(pos=top, text="")

balls = []
for i in range(2):
    ball = sphere(make_trail=True, retain=3000, trail_radius=0.04, shininess=0.8)
    ball.glow = sphere(opacity=0.15, pickable=False)   # soft halo, ignored by the mouse
    ball.tag = label(text="", height=13, box=False, line=False, opacity=0, yoffset=-38, color=color.white)
    ball.charge_tag = label(text="", height=12, box=False, line=False, opacity=0, yoffset=34, color=vector(0.75, 0.8, 0.9))
    balls.append(ball)
arrows = {
    "gravity": [arrow(color=vector(0.7, 0.4, 1), shaftwidth=0.16, pickable=False) for i in range(2)],
    "electric": [arrow(color=vector(0.2, 0.5, 1), shaftwidth=0.16, pickable=False) for i in range(2)],
}
ratio_graph = graph(width=1000, height=280)   # no canvas titles on purpose, see set_ratio_text
set_ratio_text(ratio_text["title"], ratio_text["x"])
ratio_curve = gcurve(graph=ratio_graph, color=vector(0.85, 0.2, 0.2), width=3, label="F_e / F_g")
scene.bind("mousedown", mouse_down)
scene.bind("mousemove", mouse_move)
scene.bind("mouseup", mouse_up)
scene.bind("mouseleave", mouse_up)

counters = []
for obj in [object1, object2]:
    obj["heading"] = wtext(text="")   # "Object 1", or "Earth" for the Earth and Moon preset
    obj["summary"] = wtext(text="")
    wtext(text="\n")
    for particle in [["proton_count", "Protons"], ["electron_count", "Electrons"], ["neutron_count", "Neutrons"]]:
        particle_type = particle[0]
        text = particle[1]   # reads as:  Protons [-] 1 [+]
        wtext(text="<span style='display:inline-block;width:80px;margin-left:20px'>" + text + "</span>")
        button(text=" - ", bind=on_click, obj=obj, particle_type=particle_type, amount=-1)
        counters.append([obj, particle_type, wtext(text="")])
        button(text=" + ", bind=on_click, obj=obj, particle_type=particle_type, amount=1)
    wtext(text="\n")

x = vector(1, 0, 0)   # quick checks of the force laws, shown on the page
ratio = force_ratio(gravitational_force(proton_mass, proton_mass, 1, x), electric_force(E, E, 1, x))
square = mag(gravitational_force(1, 1, 2, x))/mag(gravitational_force(1, 1, 1, x))
wtext(text=(
    "\n<b>Checks</b>   <span class='note'>Two protons: F_e/F_g = " + format_scientific(ratio, 4) + " (expected ~1.24e36)   |   "
    + "Doubling r gives " + square.toFixed(2) + " of the force (expected 0.25)</span>\n"
    + "\n<i class='note'>Notes: sizes, distances and arrow lengths are drawn for visibility, not to scale.\n(Arrows use a log "
    + "scale because the forces differ by up to 36 powers of ten.) The physics uses real SI constants.\n"
    + "Objects are idealized classical point masses/charges. Red = positive, blue = negative, gray = neutral; "
    + "bigger sphere = more mass.</i>\n"
))


# ===================== EVERY FRAME =====================

def arrow_lengths(sizes):   # log scale, screen only
    logs = [log10(f) for f in sizes if f > 0]
    if len(logs) == 0:
        return [0 for f in sizes]
    low = logs[0]
    high = logs[0]
    for value in logs:
        low = min(low, value)
        high = max(high, value)
    span = high - low
    return [0 if f == 0 else 0.4*D if span == 0 else 0.12*D + 0.28*D*(log10(f) - low)/span for f in sizes]

def update_visuals():
    p1 = sim["pos1"]*sim["scale"]
    p2 = sim["pos2"]*sim["scale"]
    positions = [p1, p2]
    for i in range(len(balls)):
        ball = balls[i]
        p = positions[i]
        ball.pos = p
        ball.glow.pos = p
        ball.tag.pos = p
        ball.charge_tag.pos = p
        px = ball.radius/max(scene.range, 1e-9)*min(scene.height, scene.width)/2 + 6   # sphere radius on screen + 6 px
        up = int(max(34, px))
        down = int(max(38, px))
        if ball.charge_tag.yoffset != up or ball.tag.yoffset != -down:   # only resend when it changes
            ball.charge_tag.yoffset = up
            ball.tag.yoffset = -down
    grav, elec = forces(sim["pos1"], sim["pos2"])
    sideways = norm(vector(p1.y - p2.y, p2.x - p1.x, 0))   # offset so the two arrows don't overlap
    force_rows = [["gravity", grav, 0.25], ["electric", elec, -0.25]]
    lengths = arrow_lengths([mag(grav), mag(elec)])
    for i in range(len(force_rows)):
        name = force_rows[i][0]
        force = force_rows[i][1]
        offset = force_rows[i][2]
        length = lengths[i]
        for j in range(len(balls)):
            a = arrows[name][j]
            a.visible = length > 0
            if a.visible:
                sign = 1 if j == 0 else -1
                direction = sign*norm(force)   # Newton's 3rd law: equal and opposite
                a.pos = positions[j] + offset*sideways + direction*balls[j].radius   # start at surface
                a.axis = direction*length
    m1, m2, q1, q2 = properties()
    kind = "attractive" if q1*q2 < 0 else "repulsive" if mag(elec) > 0 else "zero"
    ratio = force_ratio(grav, elec)
    change = (total_energy() - sim["energy_start"])/abs(sim["energy_start"]) if sim["energy_start"] else 0
    readout.text = (
        "\n" + card("Separation", format_scientific(mag(sim["pos2"] - sim["pos1"]), 3) + " m")
        + card("Gravity (purple arrow)", format_scientific(mag(grav), 3) + " N", "#7b2fbe")
        + card("Electric (blue arrow)", format_scientific(mag(elec), 3) + " N, " + kind, "#1f5fd6")
        + card("F_e / F_g", "N/A" if ratio is None else format_scientific(ratio, 3))
        + card("Time", format_scientific(sim["time"], 3) + " s")
        + card("Energy change (should stay ~0)", format_scientific(change, 1)) + "\n"
    )
    # graph: plot until the line reaches the right edge (max 3000 frames = 50 s), axes stay fixed
    if sim["running"] and ratio and sim["ratio_power"] is not None and sim["plot_frames"] < 3000:
        x = mag(sim["pos2"] - sim["pos1"])/10**sim["x_power"]
        if x >= ratio_graph.xmin and x <= ratio_graph.xmax:   # off the edge = don't draw, never move the axis
            ratio_curve.plot(x, ratio/10**sim["ratio_power"])
            sim["plot_frames"] += 1
        elif x > ratio_graph.xmax:   # just passed the right edge: finish the line exactly at the edge, then stop
            ratio_curve.plot(ratio_graph.xmax, ratio/10**sim["ratio_power"])
            sim["plot_frames"] = 3000
        else:
            sim["plot_frames"] += 1

def update_simulation():
    if sim["running"]:
        for i in range(sim["steps"]):
            # closer = stronger force = faster motion, so smaller steps (time scale grows like r^1.5)
            dt = sim["dt"]*min(1, (mag(sim["pos2"] - sim["pos1"])/sim["separation"])**1.5)
            verlet_step(dt)
            sim["time"] += dt
            if touching():
                sim["running"] = False
                run_look()
                message.text = "The objects touched, so the run stopped (the forces blow up as r -> 0).\n"
                break
    update_visuals()


apply_preset("Two protons")
while True:
    rate(60)
    update_simulation()
