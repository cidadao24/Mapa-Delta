#!/usr/bin/env python
"""
Script para gerar mapas com malha geodésica nas projeções Robinson, Equirectangular e
Lambert Azimuthal Equal Area (Polo Norte). Este script destina-se a execução em
um ambiente sem interface gráfica (por exemplo, GitHub Actions) e salva
os resultados na pasta `docs/`.

O script utiliza dados do Natural Earth (Admin 0 Countries, resolução 110m) e
constrói uma malha geodésica subdividindo um icosaedro, rotacionando-o para
garantir um pentágono sobre o Polo Norte e convertendo a malha para as
projeções desejadas. Continentes aparecem em verde, oceanos em azul e as
linhas da malha em vermelho.
"""

import matplotlib
matplotlib.use("Agg")  # usar backend não-interativo
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import geopandas as gpd
from pathlib import Path
from math import atan2, degrees, sqrt
from collections import defaultdict
from shapely.geometry import Polygon, LineString, MultiPolygon, GeometryCollection
from shapely.ops import split
import warnings

# Dicionário de projeções
PROJECTIONS = {
    "robinson": "ESRI:54030",
    "equirectangular": "EPSG:4326",
    # Lambert Azimuthal Equal Area centrado no Polo Norte
    "azimuthal": "+proj=laea +lat_0=90 +lon_0=0 +datum=WGS84 +units=m +no_defs",
}

# Caminhos para dados
DATA_DIR = Path("data")
NE_DIR = DATA_DIR / "ne_110m_admin_0_countries"
NE_SHP = NE_DIR / "ne_110m_admin_0_countries.shp"

# ============================================================================
# Geração da malha geodésica
# ============================================================================
def create_icosahedron():
    """Cria um icosaedro regular unitário (vértices normalizados)"""
    t = (1.0 + np.sqrt(5.0)) / 2.0
    verts = [
        [-1,  t,  0], [ 1,  t,  0], [-1, -t,  0], [ 1, -t,  0],
        [ 0, -1,  t], [ 0,  1,  t], [ 0, -1, -t], [ 0,  1, -t],
        [ t,  0, -1], [ t,  0,  1], [-t,  0, -1], [-t,  0,  1],
    ]
    verts = [np.array(v) / np.linalg.norm(v) for v in verts]
    faces = [
        [0, 11, 5], [0, 5, 1], [0, 1, 7], [0, 7, 10], [0, 10, 11],
        [1, 5, 9], [5, 11, 4], [11, 10, 2], [10, 7, 6], [7, 1, 8],
        [3, 9, 4], [3, 4, 2], [3, 2, 6], [3, 6, 8], [3, 8, 9],
        [4, 9, 5], [2, 4, 11], [6, 2, 10], [8, 6, 7], [9, 8, 1],
    ]
    return verts, faces

def midpoint(v1, v2):
    mid = (v1 + v2) / 2.0
    return mid / np.linalg.norm(mid)

def subdivide(vertices, faces):
    """Subdivide cada face em 4 triângulos"""
    cache = {}
    new_faces = []
    for tri in faces:
        v0, v1, v2 = tri
        key01 = tuple(sorted((v0, v1)))
        key12 = tuple(sorted((v1, v2)))
        key20 = tuple(sorted((v2, v0)))

        if key01 in cache:
            a = cache[key01]
        else:
            a = len(vertices)
            vertices.append(midpoint(vertices[v0], vertices[v1]))
            cache[key01] = a

        if key12 in cache:
            b = cache[key12]
        else:
            b = len(vertices)
            vertices.append(midpoint(vertices[v1], vertices[v2]))
            cache[key12] = b

        if key20 in cache:
            c = cache[key20]
        else:
            c = len(vertices)
            vertices.append(midpoint(vertices[v2], vertices[v0]))
            cache[key20] = c

        new_faces.extend([
            [v0, a, c], [v1, b, a], [v2, c, b], [a, b, c]
        ])
    return new_faces

def rotate_icosahedron(vertices):
    """
    Rotaciona o icosaedro para que o vértice de maior coordenada z fique em [0,0,1].
    Isso garante um pentágono no Polo Norte na malha dual.
    """
    max_z_index = int(np.argmax([v[2] for v in vertices]))
    top_vertex = vertices[max_z_index] / np.linalg.norm(vertices[max_z_index])
    # Se já estiver alinhado, não faz nada
    if np.allclose(top_vertex, [0, 0, 1], atol=1e-6):
        return vertices
    axis = np.cross(top_vertex, [0, 0, 1])
    axis_len = np.linalg.norm(axis)
    if axis_len < 1e-14:
        axis = np.array([1, 0, 0])
        axis_len = 1.0
    axis = axis / axis_len
    dot_val = np.dot(top_vertex, [0, 0, 1])
    dot_val = float(np.clip(dot_val, -1.0, 1.0))
    angle = np.arccos(dot_val)
    def rotate_vector(vec, ax, ang):
        cos_a = np.cos(ang)
        sin_a = np.sin(ang)
        return (vec * cos_a + np.cross(ax, vec) * sin_a + ax * np.dot(ax, vec) * (1 - cos_a))
    new_vertices = []
    for v in vertices:
        rv = rotate_vector(v, axis, angle)
        rv = rv / np.linalg.norm(rv)
        new_vertices.append(rv)
    return new_vertices

def generate_geodesic_mesh(frequency=4):
    verts, faces = create_icosahedron()
    # Rotaciona para pentágono no polo
    verts = rotate_icosahedron(verts)
    for _ in range(frequency - 1):
        faces = subdivide(verts, faces)
    return verts, faces

# ============================================================================
# Criação da malha dual (hexágonos e pentágonos)
# ============================================================================
def cart2lonlat(x, y, z):
    lon = degrees(atan2(y, x))
    hyp = sqrt(x*x + y*y)
    lat = degrees(atan2(z, hyp))
    return lon, lat

def normalize_longitudes(coords):
    if not coords:
        return coords
    adjusted_coords = []
    prev_lon = None
    for lon, lat in coords:
        if lon == 180:
            lon = -180
        if prev_lon is not None:
            delta = lon - prev_lon
            if delta > 180:
                lon -= 360
            elif delta < -180:
                lon += 360
        adjusted_coords.append((lon, lat))
        prev_lon = lon
    return adjusted_coords

def get_dual_polygons(vertices, faces):
    face_centers = []
    for face in faces:
        v0, v1, v2 = face
        center = (vertices[v0] + vertices[v1] + vertices[v2]) / 3.0
        center = center / np.linalg.norm(center)
        face_centers.append(center)
    vertex_to_faces = defaultdict(list)
    for i, face in enumerate(faces):
        for v in face:
            vertex_to_faces[v].append(i)
    dual_polys = []
    for v, face_indices in vertex_to_faces.items():
        centers = [face_centers[i] for i in face_indices]
        vertex = vertices[v]
        if abs(vertex[0]) < 0.1 and abs(vertex[1]) < 0.1:
            aux = np.array([1, 0, 0])
        else:
            aux = np.array([0, 0, 1])
        perp1 = np.cross(vertex, aux)
        if np.linalg.norm(perp1) == 0:
            aux = np.array([1, 0, 0])
            perp1 = np.cross(vertex, aux)
        perp1 = perp1 / np.linalg.norm(perp1)
        perp2 = np.cross(vertex, perp1)
        perp2 = perp2 / np.linalg.norm(perp2)
        angles = []
        for center in centers:
            vec = center - vertex * np.dot(center, vertex)
            x = np.dot(vec, perp1)
            y = np.dot(vec, perp2)
            angle = atan2(y, x)
            angles.append(angle)
        sorted_faces = [face for _, face in sorted(zip(angles, face_indices), key=lambda pair: pair[0])]
        sorted_centers = [face_centers[i] for i in sorted_faces]
        polygon_coords = [cart2lonlat(c[0], c[1], c[2]) for c in sorted_centers]
        adjusted_coords = normalize_longitudes(polygon_coords)
        poly = Polygon(adjusted_coords)
        if not poly.is_valid:
            poly = poly.buffer(0)
        if not poly.is_empty:
            dual_polys.append(poly)
    return dual_polys

# ============================================================================
# Funções utilitárias para antimeridiano
# ============================================================================
def split_polygon_on_antimeridian(poly: Polygon):
    antimeridian = LineString([(180, -90), (180, 90)])
    antimeridian_west = LineString([(-180, -90), (-180, 90)])
    splitted = split(poly, antimeridian)
    if isinstance(splitted, Polygon):
        splitted = split(poly, antimeridian_west)
    if isinstance(splitted, Polygon):
        return [splitted]
    elif isinstance(splitted, (MultiPolygon, GeometryCollection)):
        return [g for g in splitted.geoms if isinstance(g, Polygon)]
    return []

def is_near_antimeridian(poly: Polygon, lon_thresh=179, lat_thresh=85):
    for lon, lat in poly.exterior.coords:
        if abs(lon) >= lon_thresh and abs(lat) < lat_thresh:
            return True
    for interior in poly.interiors:
        for lon, lat in interior.coords:
            if abs(lon) >= lon_thresh and abs(lat) < lat_thresh:
                return True
    return False

# ============================================================================
# Carregamento de dados e construção da malha
# ============================================================================
def load_world():
    """Carrega o shapefile de países ou usa fallback do GeoPandas"""
    if NE_SHP.exists():
        world = gpd.read_file(NE_SHP)
    else:
        # fallback para evitar erro caso download falhe
        world = gpd.read_file(gpd.datasets.get_path("naturalearth_lowres"))
    return world.to_crs(4326)

def build_ocean(world):
    """Constrói geometrias de oceano subtraindo a união das terras"""
    global_poly = Polygon([(-180, -90), (-180, 90), (180, 90), (180, -90)])
    ocean_geom = global_poly.difference(world.unary_union)
    return gpd.GeoDataFrame({'geometry': [ocean_geom]}, crs="EPSG:4326")

def build_mesh(name: str):
    """
    Gera a malha dual (hex/pent) dividindo no antimeridiano e descartando geometrias
    próximas ao antimeridiano para projeções abertas.
    Sempre aplica overlay com oceano para desenhar apenas sobre a água.
    """
    # Gera malha dual
    verts, faces = generate_geodesic_mesh(frequency=4)
    dual = get_dual_polygons(verts, faces)
    # Divide qualquer polígono que cruze ±180°
    splitted = []
    for p in dual:
        coords = list(p.exterior.coords)
        if any(abs(lon) > 179 for lon, lat in coords):
            splitted.extend(split_polygon_on_antimeridiano(p))
        else:
            splitted.append(p)
    # Descartar polígonos próximos ao antimeridiano para projeções abertas
    if name in ("robinson", "equirectangular"):
        splitted = [p for p in splitted if not is_near_antimeridiano(p, 179, 85)]
    mesh_gdf = gpd.GeoDataFrame({'geometry': splitted}, crs="EPSG:4326")
    return mesh_gdf

# ============================================================================
# Função principal para renderizar e salvar mapas
# ============================================================================
def render_projection(proj_name: str, crs_code: str, out_file: Path):
    """
    Renderiza a projeção especificada, salvando a imagem em out_file.
    Inclui oceanos, continentes e malha geodésica.
    """
    warnings.filterwarnings("ignore")
    world = load_world()
    ocean = build_ocean(world)
    mesh = build_mesh(proj_name)
    # Intersecta malha com oceano (apenas geometrias sobre oceano)
    try:
        mesh_ocean = gpd.overlay(mesh, ocean, how='intersection', keep_geom_type=False)
    except ValueError:
        mesh_ocean = gpd.GeoDataFrame(columns=mesh.columns, crs=mesh.crs)
    mesh_full = pd.concat([mesh_ocean, mesh], ignore_index=True)
    # Reprojeta
    world_p = world.to_crs(crs_code)
    ocean_p = ocean.to_crs(crs_code)
    mesh_p = mesh_full.to_crs(crs_code)
    # Ajusta geometria
    for gdf in (world_p, ocean_p, mesh_p):
        if not gdf.is_valid.all():
            gdf['geometry'] = gdf['geometry'].buffer(0)
    # Configura figura
    if proj_name == "azimuthal":
        fig_size = (10, 10)
    else:
        fig_size = (12, 6)
    fig, ax = plt.subplots(figsize=fig_size)
    ax.set_aspect('equal')
    ax.axis('off')
    # Plotagem: oceanos, continentes, malha
    ocean_p.plot(ax=ax, facecolor='#ADD8E6', edgecolor='none', zorder=0)
    world_p.plot(ax=ax, facecolor='green', edgecolor='black', linewidth=0.4, zorder=1)
    mesh_p.plot(ax=ax, facecolor='none', edgecolor='red', linewidth=0.4, zorder=2)
    # Salva
    out_file.parent.mkdir(parents=True, exist_ok=True)
    plt.savefig(out_file, dpi=200, bbox_inches='tight')
    plt.close(fig)

def main():
    # Gera todas as projeções
    render_projection('robinson', PROJECTIONS['robinson'], Path('docs/robinson.png'))
    render_projection('equirectangular', PROJECTIONS['equirectangular'], Path('docs/equirectangular.png'))
    render_projection('azimuthal', PROJECTIONS['azimuthal'], Path('docs/azimuthal.png'))

if __name__ == '__main__':
    main()