from vpython import vector, mag, norm, color, canvas, button, wtext, rate, winput, checkbox, menu, slider
from vpython import sphere, arrow, label, graph, gcurve
from math import floor, isfinite, log10, sqrt
from html import escape

G = 6.67430e-11
k = 8.988e9
E = 1.602176634e-19
proton_mass = 1.67262192595e-27
electron_mass = 9.1093837139e-31
neutron_mass = 1.67492750056e-27
D = 10   # on-screen distance between the objects at the start (screen units, NOT meters)


# ===================== PHYSICS =====================

def input_validation(text):   # separation in meters from 1e-30 to 1e30, otherwise None
    try:
        value = float(text)
    except (TypeError, ValueError):
        return None
    # outside this range r**2 (and force**2 inside mag) overflows or rounds to 0 and the math crashes
    return value if isfinite(value) and 1e-30 <= value <= 1e30 else None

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
    return calculate_mass(object1), calculate_mass(object2), calculate_charge(object1), calculate_charge(object2)

def forces(pos1, pos2):   # gravity and electric force ON object 1 (r_hat points from 1 to 2)
    m1, m2, q1, q2 = properties()
    r, r_hat = mag(pos2 - pos1), norm(pos2 - pos1)
    return gravitational_force(m1, m2, r, r_hat), electric_force(q1, q2, r, r_hat)

def total_energy():
    m1, m2, q1, q2 = properties()
    r = mag(sim["pos2"] - sim["pos1"])
    if r <= 0:
        return 0.5*m1*mag(sim["vel1"])**2 + 0.5*m2*mag(sim["vel2"])**2
    return 0.5*m1*mag(sim["vel1"])**2 + 0.5*m2*mag(sim["vel2"])**2 - G*m1*m2/r + k*q1*q2/r

def verlet_step(dt):   # velocity Verlet. Newton's 3rd law: force on 2 = -(force on 1)
    m1, m2, q1, q2 = properties()
    if m1 <= 0 or m2 <= 0:   # a particle was removed while running (widget callbacks run on another thread)
        sim["running"] = False
        return
    free1 = 0 if anchor_box.checked else 1   # anchored object 1 feels the force but is held in place
    f1 = net_force(*forces(sim["pos1"], sim["pos2"]))
    sim["vel1"], sim["vel2"] = sim["vel1"] + free1*f1/m1*(dt/2), sim["vel2"] - f1/m2*(dt/2)   # half kick
    sim["pos1"], sim["pos2"] = sim["pos1"] + sim["vel1"]*dt, sim["pos2"] + sim["vel2"]*dt         # drift
    f1 = net_force(*forces(sim["pos1"], sim["pos2"]))
    sim["vel1"], sim["vel2"] = sim["vel1"] + free1*f1/m1*(dt/2), sim["vel2"] - f1/m2*(dt/2)   # half kick


# ===================== SETTINGS AND STATE =====================

object1 = {"proton_count": 1, "electron_count": 0, "neutron_count": 0, "custom": None}
object2 = {"proton_count": 1, "electron_count": 0, "neutron_count": 0, "custom": None}

presets = {   # (p, e, n) of each object, (mass, charge, name) that replaces the counts, separation (m), start in orbit?
    "Two protons": ((1, 0, 0), (1, 0, 0), None, None, 1e-10, False),
    "Proton and electron": ((1, 0, 0), (0, 1, 0), None, None, 5.29e-11, True),
    "Earth and Moon": ((0, 0, 0), (0, 0, 0), (5.972e24, 0, "Earth"), (7.342e22, 0, "Moon"), 3.844e8, True),
    "1 kg balls, +1 uC and -1 uC": ((0, 0, 0), (0, 0, 0), (1, 1e-6), (1, -1e-6), 1, False),
}

sim = {"running": False, "separation": 1e-10, "steps": 20, "time": 0, "dt": 1, "scale": 1, "energy_start": 0,
       "dragging": None, "ratio_power": None, "plot_frames": 0, "pos1": vector(0, 0, 0), "pos2": vector(0, 0, 0), "vel1": vector(0, 0, 0),
       "vel2": vector(0, 0, 0)}

def touching():   # closer on screen than the two sphere radii
    return mag(sim["pos2"] - sim["pos1"])*sim["scale"] < balls[0].radius + balls[1].radius

# Graph titles are drawn by CSS (outside the flot canvas), because GlowScript paints canvas titles only once and any
# re-plot (data, axis range, resize) wipes them. Text lives in ::before (title), ::after (x title) and the tick-label
# div's ::before (rotated y title) of #graph0; a <style> wtext holds the rules and is rewritten from here.
def css_str(t):
    return '"' + t.replace("\\", "\\\\").replace('"', '\\"') + '"'

ratio_text = {"title": "F_e / F_g vs distance", "x": "separation (m)"}

def set_ratio_text(title, xtitle):
    ratio_text["title"], ratio_text["x"] = title, xtitle
    graph_text_css_widget.text = (f"<style>#graph0::before {{ content: {css_str(title)}; }}"
                                  f"  #graph0::after {{ content: {css_str(xtitle)}; }}"
                                  f"  #graph0 .tickLabels::before {{ content: {css_str('F_e / F_g')}; }}</style>")

def restart(pos1=None, pos2=None):   # no positions given = line up on the x axis, center of mass at the origin
    m1, m2, q1, q2 = properties()
    if pos1 is None:
        r = sim["separation"]
        share1 = m2/(m1 + m2) if m1 + m2 > 0 and not anchor_box.checked else 0.5
        pos1, pos2 = vector(-r*share1, 0, 0), vector(r*(1 - share1), 0, 0)
        sim["scale"] = D/r
        scene.center, scene.range, zoom_slider.value = vector(0, 0, 0), 0.8*D, 0
    r_vec = pos2 - pos1
    r = mag(r_vec)
    if r <= 0:   # same spot: fall back to the last good separation
        pos1, pos2 = vector(-sim["separation"]/2, 0, 0), vector(sim["separation"]/2, 0, 0)
        r_vec, r = pos2 - pos1, mag(pos2 - pos1)
    sim.update(dragging=None, running=False, time=0, separation=r, pos1=pos1, pos2=pos2, vel1=vector(0, 0, 0),
               vel2=vector(0, 0, 0), dt=1)
    net = net_force(*forces(pos1, pos2))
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
                sim["vel1"], sim["vel2"] = -sideways*v*m2/(m1 + m2), sideways*v*m1/(m1 + m2)   # total momentum 0
        elif orbit_box.checked:
            message.text = "No attraction, so no orbit: the objects start at rest.\n"
    sim["energy_start"] = total_energy()
    run_look()
    separation_box.text = f"{r:.4g}"
    for ball in balls:
        ball.clear_trail()
    # F_e / F_g vs separation, drawn live: first point at the starting separation, more added as the objects move
    if G*m1*m2 > 0 and q1*q2 != 0:
        ratio = k*abs(q1*q2)/(G*m1*m2)
        sim["ratio_power"] = int(log10(ratio))   # the graph can't draw numbers like 1e36, so plot in units of 10^power
        sim["x_power"] = floor(log10(r))   # tiny separations (1e-10 m) break the axis too, so x is in units of 10^power
        x = r/10**sim["x_power"]
        ratio_curve.data = [(x, ratio/10**sim["ratio_power"])]
        ratio_graph.ymin, ratio_graph.ymax = 0, 1.5*ratio/10**sim["ratio_power"]   # a flat line needs a y range to show up
        ratio_graph.xmin, ratio_graph.xmax = x, 2*x  # fixed x range: start separation (left edge) to twice it
        set_ratio_text(f"F_e / F_g vs separation, first 5 s of the run (y in units of 10^{sim['ratio_power']}): "
                       "flat, so the ratio does not depend on distance",
                       f"separation (in units of 10^{sim['x_power']} m)")
    else:
        sim["ratio_power"] = None
        ratio_curve.delete()
        set_ratio_text("F_e / F_g vs separation: no ratio here (one of the forces is zero)", "separation (m)")
    sim["plot_frames"] = 0   # restart = a fresh graph

def refresh_ui():
    m1, m2, q1, q2 = properties()
    for obj, particle_type, display in counters:
        display.text = f"<span style='display:inline-block;width:36px;text-align:center'>{obj[particle_type]}</span>"
    for number, obj, m, q, ball in [(1, object1, m1, q1, balls[0]), (2, object2, m2, q2, balls[1])]:
        name = obj["custom"][2] if obj["custom"] and len(obj["custom"]) > 2 else f"Object {number}"   # Earth/Moon get their own names
        obj["heading"].text = f"\n<b>{name}</b>     "
        obj["summary"].text = f"<span class='note'>Mass: {m:.3e} kg | Charge: {q:.3e} C" + (" (preset)" if obj["custom"] else "") + "</span>"
        ball.radius = 0.25 + 0.35*(m/max(m1, m2))**(1/6) if m > 0 else 0.25   # heavier = bigger (not to scale)
        ball.color = vector(1, 0.3, 0.25) if q > 0 else vector(0.3, 0.55, 1) if q < 0 else vector(0.7, 0.7, 0.7)
        ball.trail_color = ball.glow.color = ball.color
        ball.glow.radius = 1.7*ball.radius
        ball.tag.text = name                                            # name under the sphere
        ball.charge_tag.text = "neutral" if q == 0 else f"{q:+.3e} C"   # charge above it

def apply_preset(name):
    if name in presets:   # "Custom" keeps the current settings
        counts1, counts2, custom1, custom2, sim["separation"], orbit_box.checked = presets[name]
        for obj, counts, custom in [(object1, counts1, custom1), (object2, counts2, custom2)]:
            obj.update(proton_count=counts[0], electron_count=counts[1], neutron_count=counts[2], custom=custom)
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
    changed_setting(keep_positions=True)

def separation_entered(b):
    value = input_validation(b.text)
    if value is None:
        message.text = f"'{escape(b.text)}' is not valid. Enter a separation from 1e-30 to 1e30 meters.\n"
        b.text = f"{sim['separation']:.4g}"   # put the last good value back in the box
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
    for i, ball in enumerate(balls):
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
    moving, other = ("pos1", "pos2") if sim["dragging"] == 0 else ("pos2", "pos1")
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
      box-shadow: 0 0 0 30px #fff, 0 0 0 31px #b9c0cc, 2px 2px 3px 31px rgba(0,0,0,0.2); }   /* white paper (30px ring) holds the CSS titles; stroke + shadow around it */
  .glowscript-graph::before, .glowscript-graph::after { position: absolute; left: 0; width: 100%; text-align: center;
      font: 13px Arial, sans-serif; color: #000; pointer-events: none; white-space: nowrap; }
  .glowscript-graph::before { top: -22px; }   /* title above the box */
  .glowscript-graph::after { top: 100%; margin-top: 6px; }   /* x title below the box */
  .glowscript-graph .tickLabels::before { position: absolute; left: -26px; top: 0; width: 282px; height: 16px; text-align: center;
      font: 13px Arial, sans-serif; color: #000; white-space: nowrap; transform-origin: 0 0; transform: translate(0, 282px) rotate(-90deg); }   /* y title, rotated, left of the box */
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
    return f"<span class='card'><small>{name}</small><b style='color:{colour}'>{value}</b></span>"


scene = canvas(title="<b>Gravity vs Electromagnetism</b>: two idealized point objects (drag a sphere to move it)\n",
               width=1000, height=480, background=vector(0.03, 0.03, 0.07),
               userzoom=False)   # built-in zoom has no limits, so we use our own zoom slider instead
top = scene.title_anchor   # main controls and live numbers go ABOVE the 3D view
wtext(pos=top, text=STYLE)
graph_text_css_widget = wtext(pos=top, text="")   # filled in by set_ratio_text() (called from restart)
wtext(pos=top, text="<span class='lbl'>Preset</span>")
preset_menu = menu(pos=top, choices=list(presets) + ["Custom"], bind=lambda m: apply_preset(m.selected))
wtext(pos=top, text="  ")
run_button = button(pos=top, text="Run", bind=run_click, color=color.white)
run_look()
button(pos=top, text="Restart", bind=lambda b: restart())
wtext(pos=top, text="<span class='lbl'>Speed</span>")
speed_slider = slider(pos=top, min=1, max=200, step=1, value=20, length=140, bind=lambda s: sim.update(steps=int(s.value)))
wtext(pos=top, text="<span class='lbl'>Zoom</span>")   # slider -2..2 = zoom 1/4x .. 4x (each step of 1 doubles it)
zoom_slider = slider(pos=top, min=-2, max=2, step=0.05, value=0, length=120,
                     bind=lambda s: setattr(scene, "range", 0.8*D/2**s.value))
# Workaround for a VPython bug: its browser side remembers each slider's last value and skips the first move.
# This small script clears that memory every time you drag a slider, so Python always gets the new value.
wtext(pos=top, text=f"""<script>
if (typeof lastsliders !== 'undefined') {{
    $('.ui-slider').slice(-2).each(function(i) {{
        const id = [{speed_slider.idx}, {zoom_slider.idx}][i];
        lastsliders[id] = {{}};
        $(this).on('slidechange', function(e) {{ if (e.originalEvent) lastsliders[id] = {{}}; }});
    }});
}}
</script>""")
wtext(pos=top, text="\n<span class='lbl'>Separation (m)</span>")
separation_box = winput(pos=top, type="string", width=100, bind=separation_entered)
wtext(pos=top, text="   ")
orbit_box = checkbox(pos=top, text="Start in orbit   ", bind=lambda c: restart())
anchor_box = checkbox(pos=top, text="Anchor object 1", bind=lambda c: restart())
readout = wtext(pos=top, text="")
message = wtext(pos=top, text="")

balls = []
for i in range(2):
    ball = sphere(make_trail=True, retain=3000, trail_radius=0.04, shininess=0.8)
    ball.glow = sphere(opacity=0.15, pickable=False)   # soft halo, ignored by the mouse
    ball.tag = label(text="", height=13, box=False, line=False, opacity=0, yoffset=-38, color=color.white)
    ball.charge_tag = label(text="", height=12, box=False, line=False, opacity=0, yoffset=34, color=vector(0.75, 0.8, 0.9))
    balls.append(ball)
arrows = {name: [arrow(color=c, shaftwidth=0.16, pickable=False) for i in range(2)]
          for name, c in [("gravity", vector(0.7, 0.4, 1)), ("electric", vector(0.2, 0.5, 1))]}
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
    for particle_type, text in [("proton_count", "Protons"), ("electron_count", "Electrons"),
                                ("neutron_count", "Neutrons")]:   # reads as:  Protons [-] 1 [+]
        wtext(text=f"<span style='display:inline-block;width:80px;margin-left:20px'>{text}</span>")
        button(text=" - ", bind=on_click, obj=obj, particle_type=particle_type, amount=-1)
        counters.append((obj, particle_type, wtext(text="")))
        button(text=" + ", bind=on_click, obj=obj, particle_type=particle_type, amount=1)
    wtext(text="\n")

x = vector(1, 0, 0)   # quick checks of the force laws, shown on the page
ratio = force_ratio(gravitational_force(proton_mass, proton_mass, 1, x), electric_force(E, E, 1, x))
square = mag(gravitational_force(1, 1, 2, x))/mag(gravitational_force(1, 1, 1, x))
wtext(text=f"\n<b>Checks</b>   <span class='note'>Two protons: F_e/F_g = {ratio:.4e} (expected ~1.24e36)   |   "
           f"Doubling r gives {square:.2f} of the force (expected 0.25)</span>\n"
           "\n<i class='note'>Notes: sizes, distances and arrow lengths are drawn for visibility, not to scale.\n(Arrows use a log "
           "scale because the forces differ by up to 36 powers of ten.) The physics uses real SI constants.\n"
           "Objects are idealized classical point masses/charges. Red = positive, blue = negative, gray = neutral; "
           "bigger sphere = more mass.</i>\n")


# ===================== EVERY FRAME =====================

def arrow_lengths(sizes):   # log scale, screen only
    logs = [log10(f) for f in sizes if f > 0]
    if not logs:
        return [0 for f in sizes]
    low, span = min(logs), max(logs) - min(logs)
    return [0 if f == 0 else 0.4*D if span == 0 else 0.12*D + 0.28*D*(log10(f) - low)/span for f in sizes]

def update_visuals():
    p1, p2 = sim["pos1"]*sim["scale"], sim["pos2"]*sim["scale"]
    for ball, p in [(balls[0], p1), (balls[1], p2)]:
        ball.pos = ball.glow.pos = ball.tag.pos = ball.charge_tag.pos = p
        px = ball.radius/max(scene.range, 1e-9)*min(scene.height, scene.width)/2 + 6   # sphere radius on screen + 6 px
        up, down = int(max(34, px)), int(max(38, px))
        if ball.charge_tag.yoffset != up or ball.tag.yoffset != -down:   # only resend when it changes
            ball.charge_tag.yoffset, ball.tag.yoffset = up, -down
    grav, elec = forces(sim["pos1"], sim["pos2"])
    sideways = norm(vector(p1.y - p2.y, p2.x - p1.x, 0))   # offset so the two arrows don't overlap
    for (name, force), length, offset in zip([("gravity", grav), ("electric", elec)],
                                             arrow_lengths([mag(grav), mag(elec)]), [0.25, -0.25]):
        for a, p, ball, sign in [(arrows[name][0], p1, balls[0], 1), (arrows[name][1], p2, balls[1], -1)]:
            a.visible = length > 0
            if a.visible:
                direction = sign*norm(force)   # Newton's 3rd law: equal and opposite
                a.pos, a.axis = p + offset*sideways + direction*ball.radius, direction*length   # start at surface
    m1, m2, q1, q2 = properties()
    kind = "attractive" if q1*q2 < 0 else "repulsive" if mag(elec) > 0 else "zero"
    ratio = force_ratio(grav, elec)
    change = (total_energy() - sim["energy_start"])/abs(sim["energy_start"]) if sim["energy_start"] else 0
    readout.text = ("\n" + card("Separation", f"{mag(sim['pos2'] - sim['pos1']):.3e} m")
                    + card("Gravity (purple arrow)", f"{mag(grav):.3e} N", "#7b2fbe")
                    + card("Electric (blue arrow)", f"{mag(elec):.3e} N, {kind}", "#1f5fd6")
                    + card("F_e / F_g", "N/A" if ratio is None else f"{ratio:.3e}")
                    + card("Time", f"{sim['time']:.3e} s")
                    + card("Energy change (should stay ~0)", f"{change:.1e}") + "\n")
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
