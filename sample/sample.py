from __future__ import annotations

from drift import Particle, advance_uniform


def main() -> None:
    particle = Particle(position=[0.0, 0.0, 0.0], velocity=[0.0, 0.0, 0.0])
    particle = advance_uniform(
        particle,
        charge=1.0,
        mass=1.0,
        electric_field=[1.0, 0.0, 0.0],
        magnetic_field=[0.0, 0.0, 0.0],
        dt=0.1,
    )
    print("position =", particle.position)
    print("velocity =", particle.velocity)


if __name__ == "__main__":
    main()

