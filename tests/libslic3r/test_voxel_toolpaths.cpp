#include <catch2/catch_test_macros.hpp>
#include <catch2/generators/catch_generators.hpp>
#include "libslic3r/Arachne/WallToolPaths.hpp"
#include "libslic3r/ClipperUtils.hpp"
#include "libslic3r/Fill/FillConcentric.hpp"
#include "libslic3r/Fill/FillConcentricInternal.hpp"
#include "libslic3r/Flow.hpp"
#include "libslic3r/PerimeterGenerator.hpp"
#include "libslic3r/ExtrusionEntityCollection.hpp"
#include "libslic3r/VariableWidth.hpp"

using namespace Slic3r;
using namespace Slic3r::Arachne;

TEST_CASE("Odd walls join only across a short facing gap inside the material", "[Arachne][VoxelToolpaths]")
{
    struct Stitcher : WallToolPaths { using WallToolPaths::stitchToolPaths; };
    const coord_t width = scaled<coord_t>(0.6);
    Point start = Point::new_scale(2.5, 1), end = Point::new_scale(5, 1);
    Polygons material{Polygon::new_scale({{0,0}, {6,0}, {6,5}, {0,5}})};
    bool odd = true, join = false;
    SECTION("Facing ends within their local bead width join") { join = true; }
    SECTION("A gap wider than the bead stays open") { start = Point::new_scale(2.8, 1); }
    SECTION("A right angle stays open") { end = Point::new_scale(2.5, 4); }
    SECTION("Even walls use the nominal distance") { odd = false; }
    SECTION("A connector across a cutout stays open") {
        material.push_back(Polygon::new_scale({{2.1,0.5}, {2.1,1.5}, {2.4,1.5}, {2.4,0.5}}));
    }
    ExtrusionLine a(0, odd), b(0, odd);
    a.junctions = {{Point::new_scale(0.5, 1), width, 0}, {Point::new_scale(2, 1), width, 0}};
    b.junctions = {{start, width, 0}, {end, width, 0}};
    std::vector<VariableWidthLines> walls{{a, b}};
    Stitcher::stitchToolPaths(walls, scaled<coord_t>(0.4), material);
    REQUIRE(walls.front().size() == (join ? 1 : 2));
    for (const auto &line : walls.front()) {
        CHECK_FALSE(line.is_closed);
        CHECK(line.size() == (join ? 4 : 2));
    }
}

TEST_CASE("Ordinary rectangular islands retain separate closed walls and infill interiors", "[Arachne][VoxelToolpaths]")
{
    const double nozzle = GENERATE(0.2, 0.4);
    const Flow flow(1.1 * nozzle, 0.5 * nozzle, nozzle);
    const Polygons outline{Polygon::new_scale({{0,0},{10,0},{10,6},{0,6}}),
                           Polygon::new_scale({{11,0},{21,0},{21,6},{11,6}})};
    WallToolPathsParams params;
    params.min_bead_width = 0.85 * nozzle;
    params.min_feature_size = 0.25 * nozzle;
    WallToolPaths walls(outline, flow.scaled_spacing(), flow.scaled_spacing(), 1, 0, flow.height(), params);
    const auto &levels = walls.getToolPaths();
    REQUIRE(levels.size() == 1);
    REQUIRE(levels.front().size() == 2);
    for (const auto &wall : levels.front())
        CHECK(wall.is_closed);
    const auto interiors = union_ex(walls.getInnerContour());
    REQUIRE(interiors.size() == 2);
    CHECK(diff_ex(interiors, outline).empty());
    CHECK(diff_ex(offset_ex(outline, -1.1 * flow.scaled_spacing()), interiors).empty());
}

TEST_CASE("An ordinary parallel sided gap retains its centerline and width", "[MedialAxis][VoxelToolpaths]")
{
    const ExPolygon strip(Polygon::new_scale({{0,0},{8,0},{8,0.4},{0,0.4}}));
    ThickPolylines ordinary, gap;
    strip.medial_axis(scale_(0.2), scale_(0.6), &ordinary);
    strip.medial_axis(scale_(0.2), scale_(0.6), &gap, true);
    REQUIRE(ordinary.size() == 1);
    REQUIRE(gap.size() == 1);
    CHECK(gap.front().points == ordinary.front().points);
    CHECK(gap.front().width == ordinary.front().width);
    const Point center = Point::new_scale(4, 0.2);
    CHECK(center.distance_to(center.projection_onto(gap.front())) < scale_(0.001));
    CHECK(gap.front().length() > scale_(7));
}

TEST_CASE("A concentric seam preserves center paths and their extrusion widths", "[Fill][VoxelToolpaths]")
{
    ThickPolyline line;
    line.points = {{0,0}, {100000,0}, {100000,100000}, {0,100000}, {0,0}};
    line.width = {200000,210000,210000,220000,220000,230000,230000,200000};
    SECTION("Open center strokes have no seam") {
        line.points.resize(2);
        line.width.resize(2);
        const ThickPolyline original = line;
        clip_concentric_loop(line, 200000);
        CHECK(line.points == original.points);
        CHECK(line.width == original.width);
    }
    SECTION("Zero seam gap preserves the closed ring") {
        const ThickPolyline original = line;
        clip_concentric_loop(line, 0);
        CHECK(line.points == original.points);
        CHECK(line.width == original.width);
    }
    SECTION("A seam longer than the small ring leaves a printable path") {
        clip_concentric_loop(line, 450000);
        REQUIRE(line.is_valid());
        CHECK(line.points.size() == 3);
        CHECK(line.width.size() == 4);
        CHECK(line.last_point() == Point(100000,100000));
    }
    SECTION("Trimming across a vertex interpolates the new terminal width") {
        clip_concentric_loop(line, 150000);
        REQUIRE(line.width.size() == 2 * (line.size() - 1));
        CHECK(line.last_point() == Point(50000,100000));
        CHECK(std::abs(line.width.back() - 225000.) < 1.);
    }
}

TEST_CASE("Gap fill follows printable changes in width along a stepped corridor", "[MedialAxis][VoxelToolpaths]")
{
    // One sloping edge opposite ten voxel steps. The marked location lies at a step transition.
    const double step = 0.45, slope = 0.55, width = 0.4;
    std::vector<Vec2d> outline{{0,0}, {10*step,10*step*slope}, {10*step,10*step*slope+width}};
    for (int i = 9; i >= 0; --i) {
        outline.emplace_back(i*step, (i+1)*step*slope+width);
        outline.emplace_back(i*step, i*step*slope+width);
    }
    const ExPolygon corridor(Polygon::new_scale(outline));
    ThickPolylines paths;
    corridor.medial_axis(scale_(0.05), scale_(0.8), &paths, true);
    const double x = 0.945;
    const Point target = Point::new_scale(x, x*slope + 0.5*(width + 0.5*step*slope));
    CHECK(std::any_of(paths.begin(), paths.end(), [&](const ThickPolyline &p) {
        return target.distance_to(target.projection_onto(p)) < scale_(0.04);
    }));
}

TEST_CASE("Concentric infill covers the center of small circular columns", "[Fill][Arachne][VoxelToolpaths]")
{
    const double radius = GENERATE(1.16, 1.36, 2.34, 2.54);
    const Flow flow(0.22, 0.1, 0.2);
    const coord_t spacing = flow.scaled_spacing();
    std::vector<Vec2d> rim;
    for (int i = 0; i < 96; ++i) {
        const double angle = 2 * PI * i / 96;
        rim.emplace_back(radius * std::cos(angle), radius * std::sin(angle));
    }
    const ExPolygon disk(Polygon::new_scale(rim));
    Polygons outline = offset(offset_ex(disk, -0.5f * spacing), 0.5f * spacing);
    if (GENERATE(false, true)) {
        Polygons rows;
        const double voxel = 0.05;
        for (int row = -int(radius / voxel); row < int(radius / voxel); ++row) {
            const double y = (row + 0.5) * voxel;
            const double x = std::round(std::sqrt(radius * radius - y * y) / voxel) * voxel;
            rows.push_back(Polygon::new_scale({{-x,row*voxel},{x,row*voxel},{x,(row+1)*voxel},{-x,(row+1)*voxel}}));
        }
        outline = union_(rows);
    }
    const auto loops = circular_fill_loops(outline, spacing, scaled<coord_t>(0.17));
    REQUIRE_FALSE(loops.empty());
    ExtrusionEntityCollection emitted;
    const auto seam_gap = GENERATE(0, 20000); // 0% or 10% of the 0.2 mm nozzle.
    for (const auto &level : loops)
        for (const auto &line : level) {
            if (line.size() < 2)
                continue;
            auto path = to_thick_polyline(line);
            clip_concentric_loop(path, seam_gap);
            REQUIRE(path.is_valid());
            REQUIRE(path.length() > flow.scaled_width());
            variable_width({path}, erSolidInfill, flow, emitted.entities);
        }
    auto footprint = union_ex(emitted.polygons_covered_by_width());
    const auto core = offset_ex(outline, -spacing);
    REQUIRE_FALSE(core.empty());
    CHECK(opening_ex(diff_ex(core, footprint), 0.25 * spacing).empty());
    CHECK(std::any_of(footprint.begin(), footprint.end(), [](const ExPolygon &area) {
        return area.contains(Point(0,0));
    }));
}

TEST_CASE("Circular fit leaves holes, rectangular islands and sub-bead details to the ordinary generator", "[Fill][VoxelToolpaths]")
{
    const Polygon box = Polygon::new_scale({{0,0},{2,0},{2,2},{0,2}});
    const Polygon tiny = Polygon::new_scale({{0,0},{0.03,0},{0.03,0.03},{0,0.03}});
    for (const Polygons &shape : {Polygons{box}, Polygons{box, tiny}, Polygons{tiny}})
        CHECK(circular_fill_loops(shape, scaled<coord_t>(0.2), scaled<coord_t>(0.17)).empty());
}

TEST_CASE("Wall-derived infill starts inside the innermost emitted wall", "[Arachne][VoxelToolpaths]")
{
    const int count = GENERATE(1, 2, 4, 32);
    const Flow flow(0.22, 0.1, 0.2);
    const ExPolygon block(Polygon::new_scale({{0,0},{10,0},{10,8},{0,8}}));
    const Polygons outline = to_polygons(block);
    WallToolPathsParams params;
    params.min_bead_width = 0.17;
    params.min_feature_size = 0.05;
    WallToolPaths walls(outline, flow.scaled_spacing(), flow.scaled_spacing(), count, 0, flow.height(), params);
    const auto &levels = walls.getToolPaths();
    REQUIRE_FALSE(levels.empty());
    ExtrusionEntityCollection emitted;
    for (const auto &level : levels)
        for (const auto &line : level)
            variable_width({to_thick_polyline(line)}, line.inset_idx == 0 ? erExternalPerimeter : erPerimeter, flow, emitted.entities);
    const auto interior = PerimeterGenerator::dense_infill_region(block, emitted);
    if (count * 2 * flow.spacing() > 8.) {
        CHECK(levels.size() < size_t(count));
        CHECK(offset_ex(interior, -0.5 * flow.scaled_spacing()).empty());
        return;
    }
    REQUIRE(levels.size() == size_t(count));
    auto contains = [&](double x) {
        const Point p = Point::new_scale(x, 4);
        return std::any_of(interior.begin(), interior.end(), [&](const ExPolygon &area) { return area.contains(p); });
    };
    for (int i = 0; i < count; ++i)
        CHECK_FALSE(contains((i + 0.5) * flow.spacing()));
    CHECK(contains((count + 0.5) * flow.spacing()));
}
