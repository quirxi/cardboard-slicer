import trimesh

cone = trimesh.creation.cone(radius=30, height=100, sections=48)
cone.export("tests/cone/cone.stl")
cone.export("tests/cone/cone.obj")
cone.export("tests/cone/cone.ply")

sphere = trimesh.creation.icosphere(subdivisions=3, radius=25)
sphere.export("tests/sphere.stl")
print("ok")
