#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <fstream>
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/Fill/FillRectilinear.hpp"
#include "libslic3r/Fill/FillConcentric.hpp"
#include "libslic3r/Surface.hpp"
#include "libslic3r/PerimeterGenerator.hpp"
#include "libslic3r/Arachne/WallToolPaths.hpp"
#include "libslic3r/VariableWidth.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/Fill/FillConcentricInternal.hpp"

using namespace Slic3r;

static FillParams solid_params(const Flow &flow)
{
    FillParams params;
    params.flow = flow;
    params.layer_height = flow.height();
    params.density = 1.f;
    params.dont_adjust = false;
    params.extrusion_role = erSolidInfill;
    return params;
}

TEST_CASE("Dense fill restores missing spoke interiors at either nozzle size", "[DenseFillCoverage][Regression][VoxelToolpaths]")
{
    const double nozzle = GENERATE(0.2, 0.4);
    const Flow flow(1.1 * nozzle, 0.5 * nozzle, nozzle);
    const ExPolygon spoke(Polygon::new_scale({{0, 0}, {12, 0}, {12, 2}, {0, 0.8}}));
    const ExPolygons interior = offset_ex(spoke, -flow.scaled_spacing());
    ExPolygons covered = diff_ex(ExPolygons{spoke}, interior);
    if (GENERATE(false, true)) {
        const ExPolygon left(Polygon::new_scale({{-1,-1}, {6,-1}, {6,3}, {-1,3}}));
        covered = union_ex(covered, intersection_ex(interior, ExPolygons{left}));
    }
    ExtrusionEntityCollection repair;
    FillConcentricInternal::fill_empty_surface(diff_ex(ExPolygons{spoke}, covered), solid_params(flow), repair.entities);
    REQUIRE_FALSE(repair.empty());
    const ExPolygons added = union_ex(repair.polygons_covered_by_width());
    REQUIRE_FALSE(added.empty());
    const ExPolygons remaining = diff_ex(ExPolygons{spoke}, union_ex(covered, added));
    CHECK(offset_ex(remaining, -0.5 * flow.scaled_spacing()).empty());
    CHECK(offset_ex(intersection_ex(added, covered), -0.25 * flow.scaled_spacing()).empty());
}

TEST_CASE("Dense fill respects material cutouts and skips fully covered slices", "[DenseFillCoverage][Regression][VoxelToolpaths]")
{
    const Flow flow(0.22, 0.1, 0.2);
    ExPolygon material(Polygon::new_scale({{0,0}, {8,0}, {8,5}, {0,5}}));
    const Polygon neighbor = Polygon::new_scale({{2,1}, {6,1}, {6,4}, {2,4}});
    material.holes.push_back(neighbor);
    material.holes.back().reverse();
    ExtrusionEntityCollection repair;
    FillConcentricInternal::fill_empty_surface({}, solid_params(flow), repair.entities);
    CHECK(repair.empty());
    FillConcentricInternal::fill_empty_surface({material}, solid_params(flow), repair.entities);
    REQUIRE_FALSE(repair.empty());
    const ExPolygons added = union_ex(repair.polygons_covered_by_width());
    CHECK(intersection_ex(added, offset_ex(ExPolygon(neighbor), -0.5 * flow.scaled_width())).empty());
    CHECK(offset_ex(diff_ex(ExPolygons{material}, added), -0.5 * flow.scaled_spacing()).empty());
}

TEST_CASE("Dense fill covers the voxel phantom spoke left with only a wall", "[DenseFillCoverage][Regression][VoxelToolpaths]")
{
    // Material 2, voxel plane 233, contour 75. Preserve the plugin's grid and origin.
    std::ifstream input(std::string(TEST_DATA_DIR) + "/dense_fill_spoke.xy");
    REQUIRE(input.good());
    ExPolygon spoke;
    int x, y;
    while (input >> x >> y)
        spoke.contour.points.emplace_back(x * 50000 - 49425000, y * 50000 - 38825000);
    REQUIRE(spoke.contour.points.size() == 998);
    const Flow flow(0.22, 0.1, 0.2);
    const coord_t spacing = flow.scaled_spacing();
    const Polygons outline = to_polygons(offset_ex(spoke.simplify_p(scale_(0.012)), -0.5f * (flow.scaled_width() - spacing)));
    Arachne::WallToolPathsParams settings;
    settings.min_bead_width = 0.17;
    settings.min_feature_size = 0.05;
    settings.wall_transition_length = 0.2;
    settings.wall_transition_filter_deviation = 0.05;
    Arachne::WallToolPaths walls(outline, spacing, spacing, 1, 0, flow.height(), settings);
    ExtrusionEntityCollection existing, repair;
    for (const auto &level : walls.getToolPaths())
        for (const auto &line : level)
            if (line.size() > 1)
                variable_width({Arachne::to_thick_polyline(line)}, erExternalPerimeter, flow, existing.entities);
    REQUIRE_FALSE(existing.empty());
    const ExPolygons covered = union_ex(existing.polygons_covered_by_width());
    const ExPolygons missing = diff_ex(ExPolygons{spoke}, covered);
    REQUIRE(area(missing) * 1e-12 > 20.0);
    // Exercise the selected pattern on the real wall-derived interior.
    FillGoldenAngle fill;
    fill.layer_id = 232;
    fill.angle = PI / 4;
    fill.bounding_box = BoundingBox(Point::new_scale(-49.425,-38.825), Point::new_scale(49.425,38.825));
    for (const auto &island : PerimeterGenerator::dense_infill_region(spoke, existing)) {
        Surface surface(stInternalSolid, island);
        fill.spacing = flow.spacing();
        fill.fill_surface_extrusion(&surface, solid_params(flow), repair.entities);
    }
    REQUIRE_FALSE(repair.empty());
    const ExPolygons remaining = diff_ex(missing, union_ex(repair.polygons_covered_by_width()));
    CHECK(area(opening_ex(remaining, 0.5 * spacing)) * 1e-12 < 0.1);
}

TEST_CASE("A golden-angle grid can miss an entire printable strip", "[DenseFillCoverage][VoxelToolpaths]")
{
    const double nozzle = GENERATE(0.2, 0.4);
    const double width = GENERATE(0.95, 1.5) * nozzle;
    const Flow flow(1.1 * nozzle, 0.5 * nozzle, nozzle);
    PrintConfig print;
    PrintObjectConfig object;
    PrintRegionConfig config;
    config.wall_loops.value = 1;
    config.top_shell_layers.value = config.bottom_shell_layers.value = 0;
    config.sparse_infill_density.value = 100;
    config.infill_combination.value = false;
    object.wall_generator.value = PerimeterGeneratorType::Arachne;
    auto params = solid_params(flow);
    params.config = &config;
    const ExPolygon strip(Polygon::new_scale({{0,0},{20,0},{20,width},{0,width}}));
    const Surface surface(stInternalSolid, strip);
    FillGoldenAngle fill;
    fill.angle = 0.;
    fill.layer_id = 0;
    fill.spacing = flow.spacing();
    fill.bounding_box = get_extents(strip);
    fill.print_config = &print;
    fill.print_object_config = &object;
    fill.no_overlap_expolygons = {strip};
    ExtrusionEntityCollection emitted;
    config.dense_infill_from_walls.value = false;
    fill.fill_surface_extrusion(&surface, params, emitted.entities);
    REQUIRE(emitted.empty());
    config.dense_infill_from_walls.value = true;
    config.infill_combination.value = true;
    fill.fill_surface_extrusion(&surface, params, emitted.entities);
    CHECK(emitted.empty());
    config.infill_combination.value = false;
    fill.fill_surface_extrusion(&surface, params, emitted.entities);
    REQUIRE_FALSE(emitted.empty());
    const auto covered = union_ex(emitted.polygons_covered_by_width());
    CHECK(area(intersection_ex(covered, ExPolygons{strip})) > 0.95 * strip.area());
    CHECK(area(covered) < 1.20 * strip.area());
}

TEST_CASE("Unprintable slivers do not get a substitute extrusion", "[DenseFillCoverage][VoxelToolpaths]")
{
    const Flow flow(0.22, 0.1, 0.2);
    const ExPolygon sliver(Polygon::new_scale({{0,0},{20,0},{20,0.07},{0,0.07}}));
    const ExPolygon dot(Polygon::new_scale({{0,0},{0.12,0},{0.12,0.12},{0,0.12}}));
    ExtrusionEntityCollection out;
    FillConcentricInternal::fill_empty_surface({sliver, dot}, solid_params(flow), out.entities);
    CHECK(out.empty());
}

TEST_CASE("Batched concentric islands preserve individual path counts and volume", "[Fill][VoxelToolpaths]")
{
    FillConcentricInternal fill;
    auto params = solid_params(Flow(.22, .1, .2));
    params.pattern = ipConcentricInternal;
    fill.spacing = params.flow.spacing();
    fill.loop_clipping = 0;
    ExtrusionEntityCollection one, all;
    for (int i = 0; i < 400; ++i) {
        const double x = 2 * (i % 20), y = 2 * (i / 20);
        fill.no_overlap_expolygons.emplace_back(Polygon::new_scale({{x,y},{x+1,y},{x+1,y+1},{x,y+1}}));
        if (i == 0)
            fill.fill_surface_extrusion(nullptr, params, one.entities);
    }
    REQUIRE_FALSE(one.empty());
    fill.fill_surface_extrusion(nullptr, params, all.entities);
    CHECK(all.items_count() == 400 * one.items_count());
    CHECK(std::abs(all.total_volume() - 400 * one.total_volume()) < 1e-4);
}

TEST_CASE("Ordinary gap fill preserves the short paths around a square hole", "[Fill][DenseFillCoverage][VoxelToolpaths]")
{
    struct GapFill : FillMonotonic { using Fill::_create_gap_fill; } fill;
    PrintConfig print;
    PrintObjectConfig object;
    PrintRegionConfig config;
    object.gap_fill_target.value = gftEverywhere;
    object.wall_generator.value = PerimeterGeneratorType::Arachne;
    config.filter_out_gap_fill.value = 0.;
    config.sparse_infill_density.value = 100.;
    config.top_shell_layers.value = config.bottom_shell_layers.value = 0;
    config.wall_loops.value = 2;
    config.dense_infill_from_walls.value = true;
    auto params = solid_params(Flow(.45, .2, .4));
    params.config = &config;
    fill.print_config = &print;
    fill.print_object_config = &object;

    // Residual at a corner of the square hole in TestMesh::cube_with_hole, translated to the origin.
    const ExPolygon corner(Polygon({{154638,123185},{4954,185186},{4954,51503},{0,15635},{31451,0}}));
    Surface surface(stInternalSolid, corner);
    fill.no_overlap_expolygons = {corner};
    SECTION("Bottom surface") {
        surface.surface_type = stBottom;
        params.extrusion_role = erBottomSurface;
    }
    SECTION("Ordinary solid infill") { config.dense_infill_from_walls.value = false; }
    SECTION("Classic walls") { object.wall_generator.value = PerimeterGeneratorType::Classic; }
    SECTION("Top and bottom shells") { config.top_shell_layers.value = 3; }
    ExtrusionEntityCollection emitted;
    fill._create_gap_fill(&surface, params, &emitted);
    REQUIRE_FALSE(emitted.empty());
    CHECK(emitted.entities.front()->role() == erGapFill);
}
