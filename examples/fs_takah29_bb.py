# fs_takah29_bb.py
#
# https://github.com/takah29/2d-fluid-simulator
# boundary setting similar to four vertical plate bc example in takah29 NS-solver repository

import taichi as ti
import taichi.math as tm

from lb_solver.lbm_lib import lbm_skelton
from lb_utils.bback_kernel import BounceBackManager

from lb_utils.render import FluidRenderer
from lb_utils.lbm_utils import PerformanceMonitor

ti.init(arch=ti.gpu, default_fp=ti.f32)

# plates mask
import numpy as np

@ti.data_oriented
class ObstacleManager:
    def __init__(self, nd):
        self.obstacle_mask = np.zeros(nd, dtype=bool)

        wall_thickness = int(nd[0] * 0.035)
        wall_height    = int(nd[1] * 0.500)

        x_positions = [
            int(nd[0] * 0.20), int(nd[0] * 0.40), int(nd[0] * 0.60), int(nd[0] * 0.80) 
        ]

        # four vertical plates
        self.obstacle_mask[x_positions[0]:x_positions[0] + wall_thickness, nd[1] - wall_height:] = True
        self.obstacle_mask[x_positions[1]:x_positions[1] + wall_thickness, :wall_height] = True
        self.obstacle_mask[x_positions[2]:x_positions[2] + wall_thickness, nd[1] - wall_height:] = True
        self.obstacle_mask[x_positions[3]:x_positions[3] + wall_thickness, :wall_height] = True

        # block 66% of left bc to mimic partial inlet
        y1 =  nd[1] // 3
        y2 = (nd[1] * 2) // 3
        self.obstacle_mask[:2, :y1] = True
        self.obstacle_mask[:2, y2:] = True

    def apply_to_mask(self, lbm):
        lbm.mask.from_numpy(self.obstacle_mask.astype(np.float32))

# color setting from 
# https://github.com/takah29/2d-fluid-simulator/blob/main/fs/visualization.py
@ti.func
def hsv_to_rgb(h: ti.f32, s: ti.f32, v: ti.f32):
    if h == 1: h = 0
    z = ti.floor(h * 6)
    i = int(z)
    f = float(h * 6 - z)
    p = v * (1 - s)
    q = v * (1 - s * f)
    t = v * (1 - s * (1 - f))
    r = g = b = 1.0
    if   i == 0: r, g, b = v, t, p
    elif i == 1: r, g, b = q, v, p
    elif i == 2: r, g, b = p, v, t
    elif i == 3: r, g, b = p, q, v
    elif i == 4: r, g, b = t, p, v
    elif i == 5: r, g, b = v, p, q
    
    return ti.Vector([r, g, b])

@ti.func
def visualize_hue(vec: ti.template(), vs: ti.f32):
    h = ti.atan2(vec.x, vec.y) # opposite to original
    while h < 0:
        h += 2 * tm.pi
    h /= 2 * tm.pi
    
    m = vec.norm()
    range_s, range_e = 0.0, vs
    while m > range_e:
        range_s  = range_e
        range_e *= tm.e
        
    k = (m - range_s) / (range_e - range_s)

    s = v = k * 2 if k < 0.5 else 1 - (k - 0.5) * 2
    w = 0.4
    s =    w  + (1 - pow(1 - s, 3)) * (1-w)
    v = (1-w) + (1 - pow(    v, 3)) *    w
    
    return hsv_to_rgb(h, s, v)

@ti.kernel
def render_velocity(renderer: ti.template(), lbm:ti.template(), vs: ti.f32):
    for I in ti.grouped(lbm.vel):
        renderer.img_buffer[I] = visualize_hue( lbm.vel[I], vs )
        renderer._render_obstacle(lbm, I)

def render(renderer, lbm, vs):
    render_velocity(renderer, lbm, vs)
    renderer.canvas.set_image(renderer.img_buffer)
    renderer.window.show()



nd = (801, 401)
u, Re = 0.01, 100000000.0
nu = u*(nd[1]//3)/Re; omega = 1/(3*nu + 0.5)

from lb_solver.d2q9_Cumulant_kernel import ModelConfig
lbm = lbm_skelton(nd, config := ModelConfig(mode="push"), omega)

bc_manager = BounceBackManager(nd, [0, 1, 2, 2], [ [u,0], [0,0], [0,0], [0,0] ])

obstacle = ObstacleManager(nd=nd)
obstacle.apply_to_mask(lbm)

renderer = FluidRenderer(lbm, vmin=-u*10, vmax=u*10) # Taichi realtime rendering #

mlups_monitor = PerformanceMonitor(nd)

step, step_end = 0, 5000000 # |--- run your simulation ---> #
while renderer.window.running and step < step_end:
    for _ in range(100):
        f_pre, f_post = lbm.swap(step)
        config.col_stream_core(lbm, f_pre, f_post)
        bc_manager.apply_bc(lbm, config, f_pre, f_post, obstacle)
        step += 1

    render(renderer, lbm, vs=u * 2)
    mlups_monitor.update(step)

#ti.tools.imwrite(renderer.img_buffer.to_numpy(), f"img/takah29.png")
