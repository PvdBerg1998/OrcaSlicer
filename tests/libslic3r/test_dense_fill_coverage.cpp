#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include <fstream>
#include "libslic3r/Arachne/WallToolPaths.hpp"
#include "libslic3r/VariableWidth.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/Fill/FillConcentricInternal.hpp"

using namespace Slic3r;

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
    REQUIRE(FillConcentricInternal::fill_uncovered({spoke}, covered, flow, repair.entities));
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
    REQUIRE(FillConcentricInternal::fill_uncovered({material}, {material}, flow, repair.entities));
    CHECK(repair.empty());
    REQUIRE(FillConcentricInternal::fill_uncovered({material}, {}, flow, repair.entities));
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
    REQUIRE(FillConcentricInternal::fill_uncovered({spoke}, covered, flow, repair.entities));
    const ExPolygons remaining = diff_ex(missing, union_ex(repair.polygons_covered_by_width()));
    CHECK(area(opening_ex(remaining, 0.5 * spacing)) * 1e-12 < 0.1);
}

TEST_CASE("Separate bead-sized pockets do not trigger dense fill repairs", "[DenseFillCoverage][Regression][VoxelToolpaths]")
{
    const double nozzle = GENERATE(0.2, 0.4);
    const Flow flow(1.1 * nozzle, 0.5 * nozzle, nozzle);
    const double s = flow.spacing();
    ExPolygons pockets;
    for (int i = 0; i < 10; ++i) {
        const double x = 4 * i * s;
        pockets.emplace_back(Polygon::new_scale({{x,0}, {x+2*s,0}, {x+2*s,2*s}, {x,2*s}}));
    }
    const ExPolygon slice(Polygon::new_scale({{-s,-s}, {40*s,-s}, {40*s,3*s}, {-s,3*s}}));
    ExtrusionEntityCollection repair;
    REQUIRE(FillConcentricInternal::fill_uncovered({slice}, diff_ex(ExPolygons{slice}, pockets), flow, repair.entities));
    CHECK(repair.empty());
    const ExPolygon strip(Polygon::new_scale({{0,0}, {12*s,0}, {12*s,1.5*s}, {0,1.5*s}}));
    REQUIRE(FillConcentricInternal::fill_uncovered({slice}, diff_ex(ExPolygons{slice}, ExPolygons{strip}), flow, repair.entities));
    CHECK_FALSE(repair.empty());
}
