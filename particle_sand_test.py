import pygame
import random
import sys

# ======================================================
# CONFIG
# ======================================================

GRID_W = 15
GRID_H = 20
CELL_SIZE = 32       # pixel size of each cell
FPS = 30

# Colors
BLACK  = (0, 0, 0)
WHITE  = (255, 255, 255)
YELLOW = (255, 235, 59)


# ======================================================
# PARTICLE LOGIC CLASS
# ======================================================

class Particle:
    def __init__(self, x, y):
        self.x = x
        self.y = y
        self.falling = True     # your isMoving flag (True = falling, False = stopped)

    def __repr__(self):
        return f"P({self.x},{self.y},falling={self.falling})"


# ======================================================
# GRID INIT
# ======================================================

grid = [[None for _ in range(GRID_W)] for _ in range(GRID_H)]
particles = []


# ======================================================
# PYGAME INIT
# ======================================================

pygame.init()
screen = pygame.display.set_mode((GRID_W * CELL_SIZE, GRID_H * CELL_SIZE))
pygame.display.set_caption("Sand Particle Test (15x20)")
clock = pygame.time.Clock()


# ======================================================
# DRAW GRID + PARTICLES
# ======================================================

def draw():
    screen.fill(BLACK)

    # Draw particles
    for p in particles:
        if p is not None:
            pygame.draw.rect(
                screen,
                YELLOW,
                pygame.Rect(
                    p.x * CELL_SIZE,
                    p.y * CELL_SIZE,
                    CELL_SIZE,
                    CELL_SIZE
                )
            )

    # Draw grid lines
    for x in range(GRID_W):
        pygame.draw.line(screen, WHITE, (x * CELL_SIZE, 0), (x * CELL_SIZE, GRID_H * CELL_SIZE))

    for y in range(GRID_H):
        pygame.draw.line(screen, WHITE, (0, y * CELL_SIZE), (GRID_W * CELL_SIZE, y * CELL_SIZE))

    pygame.display.flip()


# ======================================================
# CREATE NEW PARTICLES AT TOP
# ======================================================

def spawn_particles():
    # Spawn 1–3 new random particles every few frames
    if random.random() < 0.2:
        for _ in range(random.randint(1, 3)):
            x = random.randint(0, GRID_W - 1)
            y = 0
            if grid[y][x] is None:
                p = Particle(x, y)
                grid[y][x] = p
                particles.append(p)


# ======================================================
# YOUR LOGIC: FALLING + STACKING LIKE YOU DESCRIBED
# ======================================================

def update_particles():
    """
    EXACT logic you described:
    From bottom → upward,
    - if bottom cell is ground: stop
    - else if below cell has a stopped particle: stop
    - else: fall
    """

    # Process bottom-up (important!)
    for y in reversed(range(GRID_H)):
        for x in range(GRID_W):

            p = grid[y][x]
            if p is None:
                continue

            # If already stopped, skip
            if not p.falling:
                continue

            below_y = y + 1

            # If below is ground
            if below_y >= GRID_H:
                p.falling = False          # Stop it
                continue

            below_cell = grid[below_y][x]

            # If below cell is empty → fall
            if below_cell is None:
                # move particle down
                grid[y][x] = None
                p.y += 1
                grid[p.y][p.x] = p
                continue

            # If below cell is a particle:
            if isinstance(below_cell, Particle):
                if below_cell.falling is False:
                    # Below is a stopped particle → stop current
                    p.falling = False
                    continue
                else:
                    # Below is still falling → current shouldn't fall yet
                    # (This matches your "system broken if below is not static")
                    # So keep falling? Or wait? You said it's broken but ignore for now.
                    # We'll let it WAIT (do nothing)
                    continue


# ======================================================
# MAIN LOOP
# ======================================================

frame = 0

while True:
    for event in pygame.event.get():
        if event.type == pygame.QUIT:
            pygame.quit()
            sys.exit()

    spawn_particles()
    update_particles()
    draw()

    clock.tick(FPS)
    frame += 1
