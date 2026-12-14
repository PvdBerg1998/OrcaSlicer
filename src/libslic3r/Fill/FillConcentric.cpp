#include "../ClipperUtils.hpp"
#include "../ExPolygon.hpp"
#include "../Surface.hpp"
#include "../VariableWidth.hpp"
#include "Arachne/WallToolPaths.hpp"

#include "FillConcentric.hpp"
#include "libslic3r/Fill/FillBase.hpp"
#include "libslic3r/BoundingBox.hpp"
#include "libslic3r/Arachne/utils/ExtrusionLine.hpp"
#include "FillCornerSmoothing.hpp"
#include "libslic3r/Point.hpp"
#include "libslic3r/Polyline.hpp"
#include "libslic3r/libslic3r.h"
#include "libslic3r/Polygon.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include "../Line.hpp"
#include "libslic3r/PrintConfig.hpp"
#include <cstddef>
#include <cassert>
#include <libslic3r/ShortestPath.hpp>
#include <utility>
#include <vector>
#include "libslic3r/ExtrusionEntity.hpp"

namespace Slic3r {

// Fit a whole number of radial bead widths across a circular column. The innermost
// centerline sits half a spacing from the axis, so its bead fills the center.
std::vector<Arachne::VariableWidthLines> circular_fill_loops(const Polygons &outline, coord_t spacing, coord_t min_width)
{
    if (outline.size() != 1 || spacing <= 0 || min_width <= 0 || outline.front().points.size() < 3)
        return {};
    const Polygon &rim = outline.front();
    const Point center = rim.bounding_box().center();
    if (!rim.contains(center))
        return {};
    double radius = std::numeric_limits<double>::max(), outer_radius = 0.;
    for (const Line &edge : rim.lines()) {
        radius = std::min(radius, center.distance_to(center.projection_onto(edge)));
        outer_radius = std::max(outer_radius, center.distance_to(edge.a));
    }
    // Allow voxel steps inside half a bead. Offset the actual contour so those
    // steps still determine the outer loops and the region's material boundary.
    if (outer_radius - radius > 0.5 * spacing)
        return {};
    // Use the area-equivalent radius so a single inward step does not
    // decide the count. Limit it to rings with a printable bead width.
    const double fit_radius = std::sqrt(std::abs(rim.area()) / PI);
    const int count = std::min(int(std::round(fit_radius / spacing)), int(fit_radius / min_width));
    if (count < 1)
        return {};
    const coord_t width = coord_t(std::round(fit_radius / count));
    if (width > 1.25 * spacing || 0.5 * width >= radius)
        return {};

    std::vector<Arachne::VariableWidthLines> loops(count);
    Polygons inset = outline;
    for (int i = 0; i < count; ++i) {
        auto &ring = loops[i].emplace_back(i, false);
        ring.is_closed = true;
        if (i + 1 == count) {
            // Deep offsets of stair steps can leave an eccentric or split
            // last loop. Fit it directly inside the rim's inscribed disk.
            constexpr int segments = 16;
            for (int j = 0; j < segments; ++j) {
                const double angle = 2. * PI * j / segments;
                const Point delta(coord_t(0.5 * width * std::cos(angle)), coord_t(0.5 * width * std::sin(angle)));
                ring.junctions.emplace_back(center + delta, width, i);
            }
        } else {
            // Reuse the previous inset instead of re-offsetting every voxel edge.
            inset = offset(inset, i == 0 ? -0.5 * width : -width, jtRound, 0.01 * spacing);
            if (inset.size() != 1 || !inset.front().contains(center))
                return {};
            for (const Point &point : inset.front().points)
                ring.junctions.emplace_back(point, width, i);
        }
        ring.junctions.push_back(ring.junctions.front());
    }
    return loops;
}

// Arachne can end a family of rings with an open centerline. Only a closed
// path has a seam. Let a very small ring retain at least half its circumference.
void clip_concentric_loop(ThickPolyline &line, coord_t seam_gap)
{
    if (seam_gap <= 0 || !line.is_valid() || !line.is_closed())
        return;
    double trim = std::min<double>(seam_gap, 0.5 * line.length());
    while (trim > 0. && line.points.size() > 1) {
        const Point &a = line.points[line.points.size() - 2];
        const Point &b = line.points.back();
        const double length = a.distance_to(b);
        if (trim < length) {
            const double t = trim / length;
            line.points.back() = lerp(b, a, t);
            line.width.back() += t * (line.width[line.width.size() - 2] - line.width.back());
            break;
        }
        trim -= length;
        line.points.pop_back();
        line.width.resize(line.width.size() - 2);
    }
}

void concentric_fill_paths(const Polygons &outline, const FillParams &params, coord_t spacing,
                           coord_t seam_gap, ThickPolylines &paths)
{
    if (outline.empty() || spacing <= 0)
        return;
    const double nozzle = params.flow.nozzle_diameter();
    const coord_t min_width = scaled<coord_t>(0.85 * nozzle);
    // Arachne uses spacing internally. A deposited bead is wider by the
    // rounded edges of the cross-section, as in variable_width().
    const coord_t min_spacing = min_width - (params.flow.scaled_width() - params.flow.scaled_spacing());
    auto loops = circular_fill_loops(outline, spacing, min_spacing);
    if (loops.empty()) {
        Arachne::WallToolPathsParams settings;
        settings.min_bead_width = 0.85 * nozzle;
        settings.min_feature_size = 0.25 * nozzle;
        settings.wall_transition_length = params.pattern == ipConcentricInternal ? 0.4 : nozzle;
        settings.wall_transition_angle = 10;
        settings.wall_transition_filter_deviation = 0.25 * nozzle;
        settings.wall_distribution_count = 1;
        const auto size = get_extents(outline).size().eval();
        const int count = std::max(size.x(), size.y()) / spacing + 1;
        Arachne::WallToolPaths walls(outline, spacing, spacing, count, 0, params.layer_height, settings);
        loops = walls.getToolPaths();
    }

    std::vector<const Arachne::ExtrusionLine*> lines;
    for (const auto &level : loops)
        for (const auto &line : level)
            if (line.size() > 1)
                lines.push_back(&line);
    if (params.fill_order != SurfaceFillOrder::Default) {
        const bool outward = params.fill_order == SurfaceFillOrder::Outward;
        std::stable_sort(lines.begin(), lines.end(), [outward](const auto *a, const auto *b) {
            return outward ? a->inset_idx > b->inset_idx : a->inset_idx < b->inset_idx;
        });
    }

    Point last(0, 0);
    for (const auto *line : lines) {
        ThickPolyline path = Arachne::to_thick_polyline(*line);
        if (line->is_closed && path.is_closed() && path.width.front() == path.width.back())
            path.start_at_index(last.nearest_point_index(path.points));
        clip_concentric_loop(path, seam_gap);
        if (path.is_valid() && path.length() >= 0.5 * min_width) {
            last = path.last_point();
            paths.emplace_back(std::move(path));
        }
    }
}

void FillConcentric::_fill_surface_single(
    const FillParams                &params, 
    unsigned int                     thickness_layers,
    const std::pair<float, Point>   &direction, 
    ExPolygon                        expolygon,
    Polylines                       &polylines_out)
{
    // no rotation is supported for this infill pattern
    BoundingBox bounding_box = expolygon.contour.bounding_box();
    
    coord_t min_spacing = scale_(this->spacing) * params.multiline;
    coord_t distance = coord_t(min_spacing / params.density);
    // A non-positive step never shrinks the region, so the inset loop below would not end.
    if (min_spacing <= 0 || distance <= 0)
        return;
    
    if (params.density > 0.9999f && !params.dont_adjust) {
        distance = this->_adjust_solid_spacing(bounding_box.size()(0), distance);
        this->spacing = unscale<double>(distance);
    }

    // Contract surface polygon by half line width to avoid excesive overlap with perimeter
    ExPolygons contracted = offset_ex(expolygon, -float(scale_(0.5 * (params.multiline - 1) * this->spacing )));

    Polygons loops = to_polygons(contracted);

    ExPolygons last { contracted };
    while (! last.empty()) {
        last = offset2_ex(last, -(distance + min_spacing/2), +min_spacing/2);
        append(loops, to_polygons(last));
    }

    // Orca: round the corners of the loops. Unlike the other patterns these are never clipped to the
    // fill region - they are its offsets - so a corner may only be rounded where the curve replacing it
    // stays inside. Rounding cuts toward the inside of the turn, which around a hole, at a concave
    // feature or across a thin region is outside the fill and would put the extrusion over a wall.
    // The reach is capped at half the distance between two loops as well: a loop is as long as the
    // object, and a corner cut by half of its side would swallow the neighbouring loops.
    auto corner_stays_inside = [&contracted](const Vec2d &from, const Vec2d &to) {
        // The straight chord between the ends of the curve is the deepest the curve can cut.
        for (const double t : { 0.25, 0.5, 0.75 }) {
            const Vec2d  sample = from + t * (to - from);
            const Point  point(coord_t(sample.x()), coord_t(sample.y()));
            if (std::none_of(contracted.begin(), contracted.end(),
                             [&point](const ExPolygon &region) { return region.contains(point); }))
                return false;
        }
        return true;
    };
    smooth_polygons_corners(loops, params.corner_smoothing(), 0.5 * distance, corner_stays_inside);

    // generate paths from the outermost to the innermost, to avoid
    // adhesion problems of the first central tiny loops
    loops = union_pt_chained_outside_in(loops);

    // Orca: an outward fill order prints the innermost loops first instead.
    if (params.fill_order == SurfaceFillOrder::Outward)
        std::reverse(loops.begin(), loops.end());
    
    // split paths using a nearest neighbor search
    size_t iPathFirst = polylines_out.size();
    Point last_pos(0, 0);
    for (const Polygon &loop : loops) {
        polylines_out.emplace_back(loop.split_at_index(last_pos.nearest_point_index(loop.points)));
        last_pos = polylines_out.back().last_point();
    }

    // Apply multiline offset if needed
    multiline_fill(polylines_out, params, spacing);

    // clip the paths to prevent the extruder from getting exactly on the first point of the loop
    // Keep valid paths only.
    size_t j = iPathFirst;
    for (size_t i = iPathFirst; i < polylines_out.size(); ++ i) {
        Polyline &line = polylines_out[i];
        if (params.full_infill() && line.is_valid() && line.is_closed() && loop_clipping > 0)
            line.clip_end(std::min<double>(loop_clipping, 0.5 * line.length()));
        else if (!params.full_infill())
            line.clip_end(loop_clipping);
        if (line.is_valid() && (!params.full_infill() || line.length() >= 0.425 * scaled<double>(params.flow.nozzle_diameter()))) {
            if (j < i)
                polylines_out[j] = std::move(polylines_out[i]);
            ++ j;
        }
    }
    if (j < polylines_out.size())
        polylines_out.erase(polylines_out.begin() + j, polylines_out.end());
    //TODO: return ExtrusionLoop objects to get better chained paths,
    // otherwise the outermost loop starts at the closest point to (0, 0).
    // We want the loops to be split inside the G-code generator to get optimum path planning.
}

ThickPolylines FillConcentric::fill_surface_arachne(const Surface *surface, const FillParams &params)
{
    ThickPolylines paths = Fill::fill_surface_arachne(surface, params);
    if (params.full_infill() && !params.dont_adjust && params.fill_order == SurfaceFillOrder::Default && !paths.empty())
        reorder_by_shortest_traverse(paths);
    return paths;
}

void FillConcentric::_fill_surface_single(const FillParams& params,
    unsigned int                   thickness_layers,
    const std::pair<float, Point>& direction,
    ExPolygon                      expolygon,
    ThickPolylines& thick_polylines_out)
{
    assert(params.use_arachne);

    // no rotation is supported for this infill pattern
    coord_t min_spacing = scaled<coord_t>(this->spacing);
    if (min_spacing <= 0)
        return;

    if (params.full_infill() && !params.dont_adjust) {
        concentric_fill_paths(offset(expolygon, float(min_spacing) / 2.f), params, min_spacing, loop_clipping, thick_polylines_out);
    }
    else {
        Polylines polylines;
        this->_fill_surface_single(params, thickness_layers, direction, expolygon, polylines);
        append(thick_polylines_out, to_thick_polylines(std::move(polylines), min_spacing));
    }
}

} // namespace Slic3r
