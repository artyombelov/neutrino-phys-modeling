import math
import random

class Detector:
    def __init__(self):
        self.R = 2
        self.N = 40
        self.r = 0.1
        self.a = 0.5
        self.pmts = {}

        self.generate_pmt(self.N, self.R)

    def generate_pmt(self, N, R):
        golden_ratio = (1 + math.sqrt(5)) / 2

        for i in range(N):
            z = 1 - 2 * i / (N - 1)
            theta = 2 * math.pi * i / golden_ratio
            R_xy= math.sqrt(1 - z**2)
            x = R_xy * math.cos(theta)
            y = R_xy * math.sin(theta)
            self.pmts[i] = [x * R, y * R, z * R]

    def is_point_in_pmt(self, point):
        px, py, pz = point

        dist_from_center = math.sqrt(px**2 + py**2 + pz**2)
        if not math.isclose(dist_from_center, self.R, rel_tol=1e-4):
            return None

        for idx, (cx, cy, cz) in self.pmts.items():
            d = math.sqrt((px - cx) ** 2 + (py - cy) ** 2 + (pz - cz) ** 2)
            if d <= self.r:
                return idx

        return None

    def trace_photons(self, origin, directions):
        hit_pmt_indices = [0] * self.N

        # Решение квадратного уравнения t^2 + 2*(r0*n)*t + (r0^2 - R^2) = 0
        for direction in directions:
            x0, y0, z0 = origin
            nx, ny, nz = direction

            r0_sq = x0 * x0 + y0 * y0 + z0 * z0
            if r0_sq > self.R * self.R:
                raise ValueError("Источник находится за пределами детектора.")

            b = x0 * nx + y0 * ny + z0 * nz
            c = r0_sq - self.R * self.R
            t = -b + math.sqrt(b * b - c)

            # Координаты пересечения со сферой детектора
            hit_points = (x0 + t * nx, y0 + t * ny, z0 + t * nz)
            pmt_idx = self.is_point_in_pmt(hit_points)
            if pmt_idx != None:
                hit_pmt_indices[pmt_idx] += 1

        return hit_pmt_indices

    def generate_photoelectrons(self):
        L = math.exp(-self.a)
        k = 0
        p = 1.0
        while p > L:
            k += 1
            p *= random.random()
        return k - 1

class Source:
    def __init__(self):
        self.Y = 10000

    def generate_directions(self, E):
        n = int(self.Y * E)

        photons = []
        for i in range(n):
            cos_theta = random.uniform(-1.0, 1.0)
            phi = random.uniform(0.0, 2.0 * math.pi)
            sin_theta = math.sqrt(1.0 - cos_theta**2)

            x = sin_theta * math.cos(phi)
            y = sin_theta * math.sin(phi)
            z = cos_theta
            photons.append([x, y, z])
        return photons

if __name__ == "__main__":
    detector = Detector()
    source = Source()

    directions = source.generate_directions(1.0)
    hit_pmt_indices = detector.trace_photons([0.0, 0.0, 0.0], directions)

    total_charge = 0
    for hits in hit_pmt_indices:
        for _ in range(hits):
            total_charge += detector.generate_photoelectrons()

    Q_expected = detector.a * source.Y * (detector.N * detector.r**2 / detector.R**2)

    print(f"Испущено фотонов: {len(directions )}")
    print(f"Попало в ФЭУ (фотонов): {sum(hit_pmt_indices)}")
    print(f"Собранный заряд: {total_charge} ф.э.")
    print(f"Ожидаемый по формуле Q: {Q_expected} ф.э.")
