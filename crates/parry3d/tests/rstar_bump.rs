use parry3d::math::{Pose, Vector};
use parry3d::shape::{Ball, Cuboid, TriMesh, TriMeshFlags};
use parry3d::transformation::intersect_meshes;

fn mesh((v, i): (Vec<Vector>, Vec<[u32; 3]>)) -> TriMesh {
    TriMesh::with_flags(v, i, TriMeshFlags::HALF_EDGE_TOPOLOGY | TriMeshFlags::ORIENTED).unwrap()
}

#[test]
fn rstar_bump_mesh_intersection() {
    let ball = mesh(Ball::new(1.0).to_trimesh(24, 24));
    let cube = mesh(Cuboid::new(Vector::new(0.8, 0.8, 0.8)).to_trimesh());
    let shifted = Pose::from_translation(Vector::new(0.5, 0.3, 0.2));
    for (name, a, b) in [("ball-ball", &ball, &ball), ("ball-cube", &ball, &cube)] {
        let out = intersect_meshes(&Pose::IDENTITY, a, false, &shifted, b, false).unwrap().expect("they overlap");
        let sum = out.vertices().iter().fold(Vector::ZERO, |s, v| s + *v);
        println!("RESULT {name}: {} vertices, {} triangles, sum {:?}", out.vertices().len(), out.indices().len(), sum);
        assert!(out.indices().len() > 10);
    }
}
