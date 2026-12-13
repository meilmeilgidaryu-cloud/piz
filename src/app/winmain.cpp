#include "engine/simulation.hpp"
#include "engine/sph_fluid.hpp"

#include <windows.h>
#include <windowsx.h>

#include <string>
#include <cmath>
#include <algorithm>
#include <array>
#include <chrono>
#include <cwchar>
#include <utility>

namespace {
constexpr wchar_t kWindowClass[] = L"PIZPhysicsWorkbench";
constexpr int kTimerId = 1;
constexpr int kPanelWidth = 252;
constexpr int kButtonWidth = 204;
constexpr int kButtonHeight = 34;
constexpr int kButtonGap = 12;
constexpr int kStartButton = 1001;
constexpr int kStepButton = 1002;
constexpr int kResetButton = 1003;
constexpr int kSpawnButton = 1004;
constexpr int kAddBodyButton = 1005;
constexpr int kMassEdit = 1006;
constexpr int kVelocityXEdit = 1007;
constexpr int kVelocityYEdit = 1008;
constexpr int kApplyPropertiesButton = 1009;
constexpr int kStaticToggleButton = 1010;
constexpr int kAddFluidButton = 1011;
constexpr int kSphSettingsButton = 1012;
constexpr int kSphPressureEdit = 1013;
constexpr int kSphViscosityEdit = 1014;
constexpr int kWavePulseButton = 1015;
constexpr int kWaveSettingsButton = 1016;

piz::Simulation g_simulation;
bool g_running = true;
HWND g_start_button = nullptr;
HWND g_step_button = nullptr;
HWND g_reset_button = nullptr;
HWND g_spawn_button = nullptr;
HWND g_add_body_button = nullptr;
HWND g_mass_edit = nullptr;
HWND g_velocity_x_edit = nullptr;
HWND g_velocity_y_edit = nullptr;
HWND g_apply_properties_button = nullptr;
HWND g_static_toggle_button = nullptr;
HWND g_add_fluid_button = nullptr;
HWND g_sph_settings_button = nullptr;
HWND g_sph_pressure_edit = nullptr;
HWND g_sph_viscosity_edit = nullptr;
HWND g_wave_pulse_button = nullptr;
HWND g_wave_settings_button = nullptr;
bool g_sph_settings_mode = false;
bool g_wave_settings_mode = false;
std::size_t g_body_serial = 0;
int g_selected_body = -1;
UINT g_dpi = 96;
int ui_scale(int value) { return MulDiv(value, static_cast<int>(g_dpi), 96); }
int panel_width() { return ui_scale(kPanelWidth); }
piz::Vector2 g_camera_center{0.0, 0.0};
double g_zoom = 32.0;
bool g_panning = false;
POINT g_last_pan_point{};

constexpr std::size_t kStepHistorySize = 120;
std::array<double, kStepHistorySize> g_step_time_history{};
std::size_t g_step_time_count = 0;
std::size_t g_step_time_write = 0;
double g_last_step_time_ms = 0.0;
std::array<HFONT, 64> g_font_cache{};

RECT simulation_viewport(HWND window) {
    RECT client{};
    GetClientRect(window, &client);
    return RECT{panel_width() + ui_scale(1), ui_scale(69), client.right - ui_scale(18), client.bottom - ui_scale(18)};
}

void camera_screen_origin(const RECT& viewport, double& x, double& y) {
    x = static_cast<double>(viewport.left + (viewport.right - viewport.left) / 2) - g_camera_center.x * g_zoom;
    y = static_cast<double>(viewport.bottom - 54) + g_camera_center.y * g_zoom;
}

piz::Vector2 screen_to_world(const RECT& viewport, int sx, int sy) {
    double ox = 0.0, oy = 0.0;
    camera_screen_origin(viewport, ox, oy);
    return {(static_cast<double>(sx) - ox) / g_zoom, (oy - static_cast<double>(sy)) / g_zoom};
}

void seed_scene() {
    g_simulation.clear();
    for (int i = 0; i < 36; ++i) {
        piz::Particle particle;
        particle.position = {static_cast<double>(i % 9) * 0.72 - 2.88,
                             7.0 + static_cast<double>(i / 9) * 0.72};
        particle.velocity = {(static_cast<double>(i % 5) - 2.0) * 0.12, 0.0};
        g_simulation.add_particle(particle);
    }
}

void add_rigid_body() {
    piz::RigidBody2D body;
    body.position = {-3.0 + static_cast<double>(g_body_serial % 7) * 0.9,
                     9.0 + static_cast<double>(g_body_serial / 7) * 0.9};
    body.mass = 2.0;
    body.moment_of_inertia = 1.0;
    body.velocity = {(static_cast<double>(g_body_serial % 3) - 1.0) * 0.35, 0.0};
    body.angle_radians = 0.18 * static_cast<double>(g_body_serial % 7) - 0.54;
    body.angular_velocity = (static_cast<double>(g_body_serial % 3) - 1.0) * 0.22;
    g_simulation.add_rigid_body(body, {0.38, 0.38});
    ++g_body_serial;
}

void add_particles(std::size_t count) {
    const std::size_t base = g_simulation.particles().size();
    for (std::size_t i = 0; i < count; ++i) {
        piz::Particle particle;
        particle.position = {static_cast<double>((base + i) % 17) * 0.38 - 3.04,
                             8.0 + static_cast<double>((base + i) / 17) * 0.42};
        particle.velocity = {(static_cast<double>((base + i) % 7) - 3.0) * 0.08, 0.0};
        g_simulation.add_particle(particle);
    }
}

void add_sph_fluid_cluster() {
    const std::size_t base = g_simulation.sph_fluid().particles().size();
    constexpr std::size_t columns = 10;
    for (std::size_t i = 0; i < 100; ++i) {
        piz::SphFluidParticle2D particle;
        particle.position = {
            4.8 + static_cast<double>((base + i) % columns) * 0.30,
            6.5 + static_cast<double>((base + i) / columns) * 0.30};
        particle.velocity = {
            (static_cast<double>((base + i) % 3) - 1.0) * 0.025, 0.0};
        particle.mass = 0.05;
        g_simulation.sph_fluid().add_particle(particle);
    }
}

bool ensure_wave_field() {
    auto& wave = g_simulation.wave_field();
    if (wave.is_configured()) return true;
    piz::WaveFieldSettings2D settings;
    settings.width = 65;
    settings.height = 49;
    settings.cell_spacing = 0.10;
    settings.wave_speed = 1.0;
    settings.damping = 0.08;
    return wave.configure(settings);
}

bool add_wave_impulse() {
    if (!ensure_wave_field()) return false;
    auto& wave = g_simulation.wave_field();
    const auto& settings = wave.settings();
    return wave.add_impulse(settings.width / 2, settings.height / 2, 1.0);
}

bool add_wave_impulse_at_world(const piz::Vector2& world_position) {
    if (!world_position.is_finite() || !ensure_wave_field()) return false;
    auto& wave = g_simulation.wave_field();
    const auto& settings = wave.settings();
    const double half_width =
        0.5 * static_cast<double>(settings.width - 1) * settings.cell_spacing;
    const double top_y = 2.5 +
        0.5 * static_cast<double>(settings.height - 1) * settings.cell_spacing;
    const double grid_x = (world_position.x + half_width) / settings.cell_spacing;
    const double grid_y = (top_y - world_position.y) / settings.cell_spacing;
    if (!std::isfinite(grid_x) || !std::isfinite(grid_y) ||
        grid_x < 1.0 || grid_y < 1.0 ||
        grid_x > static_cast<double>(settings.width - 2) ||
        grid_y > static_cast<double>(settings.height - 2))
        return false;
    const auto x = static_cast<std::size_t>(std::llround(grid_x));
    const auto y = static_cast<std::size_t>(std::llround(grid_y));
    return wave.add_impulse(x, y, 1.0);
}

bool toggle_wave_boundary_mode() {
    if (!ensure_wave_field()) return false;
    auto& wave = g_simulation.wave_field();
    const auto next_mode =
        wave.settings().boundary_mode == piz::WaveBoundaryMode2D::fixed_zero
            ? piz::WaveBoundaryMode2D::reflective
            : piz::WaveBoundaryMode2D::fixed_zero;
    return wave.set_boundary_mode(next_mode);
}

void set_button_font(HWND control) {
    if (control)
        SendMessageW(control, WM_SETFONT,
                     reinterpret_cast<WPARAM>(GetStockObject(DEFAULT_GUI_FONT)), TRUE);
}

void refresh_property_controls() {
    if (g_sph_settings_button)
        SetWindowTextW(g_sph_settings_button,
                       g_sph_settings_mode ? L"Body properties" : L"SPH settings");
    if (g_wave_settings_button)
        SetWindowTextW(g_wave_settings_button,
                       g_wave_settings_mode ? L"Body properties" : L"Wave settings");

    if (g_sph_settings_mode || g_wave_settings_mode) {
        for (HWND control : {g_mass_edit, g_velocity_x_edit, g_velocity_y_edit,
                             g_sph_pressure_edit, g_sph_viscosity_edit,
                             g_apply_properties_button}) {
            if (control) ShowWindow(control, SW_SHOW);
        }
        if (g_static_toggle_button) ShowWindow(g_static_toggle_button, SW_HIDE);

        if (g_wave_settings_mode) {
            auto settings = g_simulation.wave_field().settings();
            if (!g_simulation.wave_field().is_configured()) {
                settings.width = 65;
                settings.height = 49;
                settings.cell_spacing = 0.10;
                settings.wave_speed = 1.0;
                settings.damping = 0.08;
            }
            SetWindowTextW(g_mass_edit, std::to_wstring(settings.width).c_str());
            SetWindowTextW(g_velocity_x_edit, std::to_wstring(settings.height).c_str());
            SetWindowTextW(g_velocity_y_edit, std::to_wstring(settings.cell_spacing).c_str());
            SetWindowTextW(g_sph_pressure_edit, std::to_wstring(settings.wave_speed).c_str());
            SetWindowTextW(g_sph_viscosity_edit, std::to_wstring(settings.damping).c_str());
            if (g_apply_properties_button)
                SetWindowTextW(g_apply_properties_button, L"Apply wave");
        } else {
            const auto& settings = g_simulation.sph_fluid().settings();
            SetWindowTextW(g_mass_edit, std::to_wstring(settings.smoothing_length).c_str());
            SetWindowTextW(g_velocity_x_edit,
                           std::to_wstring(settings.boundary_particle_radius).c_str());
            SetWindowTextW(g_velocity_y_edit, std::to_wstring(settings.rest_density).c_str());
            SetWindowTextW(g_sph_pressure_edit,
                           std::to_wstring(settings.pressure_stiffness).c_str());
            SetWindowTextW(g_sph_viscosity_edit, std::to_wstring(settings.viscosity).c_str());
            if (g_apply_properties_button)
                SetWindowTextW(g_apply_properties_button, L"Apply SPH");
        }
        return;
    }

    if (g_sph_pressure_edit) ShowWindow(g_sph_pressure_edit, SW_HIDE);
    if (g_sph_viscosity_edit) ShowWindow(g_sph_viscosity_edit, SW_HIDE);
    if (g_apply_properties_button)
        SetWindowTextW(g_apply_properties_button, L"Apply values");

    const bool valid = g_selected_body >= 0 &&
        static_cast<std::size_t>(g_selected_body) < g_simulation.rigid_bodies().size();
    for (HWND control : {g_mass_edit, g_velocity_x_edit, g_velocity_y_edit,
                         g_apply_properties_button, g_static_toggle_button}) {
        if (control) ShowWindow(control, valid ? SW_SHOW : SW_HIDE);
    }
    if (!valid) return;
    const auto& body = g_simulation.rigid_bodies()[static_cast<std::size_t>(g_selected_body)];
    SetWindowTextW(g_mass_edit, std::to_wstring(body.mass).c_str());
    SetWindowTextW(g_velocity_x_edit, std::to_wstring(body.velocity.x).c_str());
    SetWindowTextW(g_velocity_y_edit, std::to_wstring(body.velocity.y).c_str());
    SetWindowTextW(g_static_toggle_button, body.is_static ? L"Make dynamic" : L"Make static");
}
bool read_finite_edit(HWND control, double& value) {
    wchar_t buffer[128]{};
    GetWindowTextW(control, buffer, 128);
    wchar_t* end = nullptr;
    value = std::wcstod(buffer, &end);
    while (end && *end == L' ') ++end;
    return end != buffer && end && *end == L'\0' && std::isfinite(value);
}

void layout_controls(HWND window) {
    RECT client{};
    GetClientRect(window, &client);
    const int x = ui_scale(24);
    int y = ui_scale(116);
    const int available_width = panel_width() - ui_scale(48);
    const int button_width = available_width < ui_scale(kButtonWidth) ? available_width : ui_scale(kButtonWidth);
    const int width = button_width > ui_scale(120) ? button_width : ui_scale(120);
    for (HWND control : {g_start_button, g_step_button, g_reset_button, g_spawn_button}) {
        if (control) {
            MoveWindow(control, x, y, width, ui_scale(kButtonHeight), TRUE);
            y += ui_scale(kButtonHeight + kButtonGap);
        }
    }
    const int action_gap = ui_scale(8);
    const int action_width = std::max(ui_scale(64), (width - action_gap) / 2);
    if (g_add_body_button)
        MoveWindow(g_add_body_button, x, y, action_width,
                   ui_scale(kButtonHeight), TRUE);
    if (g_add_fluid_button)
        MoveWindow(g_add_fluid_button, x + action_width + action_gap, y,
                   std::max(ui_scale(64), width - action_width - action_gap),
                   ui_scale(kButtonHeight), TRUE);
    const int field_width = ui_scale(60);
    const int field_height = ui_scale(25);
    const int field_gap = ui_scale(10);
    const int field_y = ui_scale(670);
    for (const auto& item : {std::pair<HWND, int>{g_mass_edit, x},
                             {g_velocity_x_edit, x + ui_scale(70)},
                             {g_velocity_y_edit, x + ui_scale(140)}}) {
        if (item.first) MoveWindow(item.first, item.second, field_y,
                                   field_width, field_height, TRUE);
    }
    if (g_wave_pulse_button)
        MoveWindow(g_wave_pulse_button, x + ui_scale(108), ui_scale(80),
                   ui_scale(96), ui_scale(27), TRUE);
    if (g_sph_settings_button)
        MoveWindow(g_sph_settings_button, x + ui_scale(108), ui_scale(608),
                   ui_scale(96), ui_scale(27), TRUE);
    if (g_wave_settings_button)
        MoveWindow(g_wave_settings_button, x, ui_scale(608),
                   ui_scale(96), ui_scale(27), TRUE);
    const int second_row_y = ui_scale(705);
    if (g_sph_pressure_edit)
        MoveWindow(g_sph_pressure_edit, x, second_row_y,
                   field_width, field_height, TRUE);
    if (g_sph_viscosity_edit)
        MoveWindow(g_sph_viscosity_edit, x + ui_scale(70), second_row_y,
                   field_width, field_height, TRUE);
    if (g_apply_properties_button) {
        const int apply_y = (g_sph_settings_mode || g_wave_settings_mode)
            ? ui_scale(740) : ui_scale(705);
        MoveWindow(g_apply_properties_button, x, apply_y,
                   ui_scale(96), ui_scale(30), TRUE);
    }
    if (g_static_toggle_button)
        MoveWindow(g_static_toggle_button, x + ui_scale(104), ui_scale(705),
                   ui_scale(100), ui_scale(30), TRUE);
}

HFONT cached_font(int size, bool bold) {
    const int bounded_size = std::clamp(size, 1, 31);
    const std::size_t index = static_cast<std::size_t>(
        bounded_size * 2 + (bold ? 1 : 0));
    if (!g_font_cache[index]) {
        LOGFONTW font{};
        font.lfHeight = -ui_scale(bounded_size);
        font.lfWeight = bold ? FW_BOLD : FW_NORMAL;
        font.lfQuality = CLEARTYPE_QUALITY;
        wcscpy_s(font.lfFaceName, L"Segoe UI");
        g_font_cache[index] = CreateFontIndirectW(&font);
    }
    return g_font_cache[index] ? g_font_cache[index] :
        static_cast<HFONT>(GetStockObject(DEFAULT_GUI_FONT));
}

void clear_font_cache() noexcept {
    for (auto& font : g_font_cache) {
        if (font) {
            DeleteObject(font);
            font = nullptr;
        }
    }
}

void draw_text(HDC dc, int x, int y, const std::wstring& value,
               COLORREF color, int size = 16, bool bold = false) {
    HGDIOBJ previous = SelectObject(dc, cached_font(size, bold));
    SetBkMode(dc, TRANSPARENT);
    SetTextColor(dc, color);
    TextOutW(dc, x, y, value.c_str(), static_cast<int>(value.size()));
    SelectObject(dc, previous);
}

void fill_rect(HDC dc, const RECT& rect, COLORREF color) {
    HBRUSH brush = CreateSolidBrush(color);
    FillRect(dc, &rect, brush);
    DeleteObject(brush);
}

void paint_performance_overlay(HDC dc, const RECT& viewport) {
    const int card_width = ui_scale(250);
    const int card_height = ui_scale(96);
    RECT card{viewport.right - card_width - ui_scale(14),
              viewport.top + ui_scale(12),
              viewport.right - ui_scale(14),
              viewport.top + ui_scale(12) + card_height};
    fill_rect(dc, card, RGB(22, 31, 45));
    HBRUSH border = CreateSolidBrush(RGB(61, 82, 108));
    FrameRect(dc, &card, border);
    DeleteObject(border);

    draw_text(dc, card.left + ui_scale(12), card.top + ui_scale(7),
              L"CPU UPDATE TIME", RGB(145, 177, 211), 10, true);

    double peak_ms = 0.0;
    for (std::size_t i = 0; i < g_step_time_count; ++i) {
        const std::size_t index =
            (g_step_time_write + kStepHistorySize - g_step_time_count + i) %
            kStepHistorySize;
        peak_ms = std::max(peak_ms, g_step_time_history[index]);
    }
    wchar_t summary[96]{};
    swprintf_s(summary, L"LAST %.3f ms   PEAK %.3f ms",
               g_last_step_time_ms, peak_ms);
    const double graph_scale_ms = std::max(peak_ms, 0.01);
    draw_text(dc, card.left + ui_scale(12), card.top + ui_scale(23),
              std::wstring(summary), RGB(226, 235, 247), 9, true);

    RECT plot{card.left + ui_scale(12), card.top + ui_scale(43),
              card.right - ui_scale(12), card.bottom - ui_scale(10)};
    fill_rect(dc, plot, RGB(13, 20, 31));
    HPEN grid_pen = CreatePen(PS_SOLID, 1, RGB(39, 54, 73));
    HGDIOBJ previous_pen = SelectObject(dc, grid_pen);
    const int middle_y = plot.top + (plot.bottom - plot.top) / 2;
    MoveToEx(dc, plot.left, middle_y, nullptr);
    LineTo(dc, plot.right, middle_y);
    SelectObject(dc, previous_pen);
    DeleteObject(grid_pen);

    if (g_step_time_count > 1) {
        HPEN line_pen = CreatePen(PS_SOLID, ui_scale(2), RGB(91, 215, 175));
        previous_pen = SelectObject(dc, line_pen);
        const int plot_width = plot.right - plot.left - 1;
        const int plot_height = plot.bottom - plot.top - 2;
        for (std::size_t i = 0; i < g_step_time_count; ++i) {
            const std::size_t index =
                (g_step_time_write + kStepHistorySize - g_step_time_count + i) %
                kStepHistorySize;
            const double normalized = std::clamp(
                g_step_time_history[index] / graph_scale_ms, 0.0, 1.0);
            const int x = plot.left + static_cast<int>(
                i * static_cast<std::size_t>(plot_width) /
                (g_step_time_count - 1));
            const int y = plot.bottom - 1 -
                static_cast<int>(normalized * static_cast<double>(plot_height));
            if (i == 0) MoveToEx(dc, x, y, nullptr);
            else LineTo(dc, x, y);
        }
        SelectObject(dc, previous_pen);
        DeleteObject(line_pen);
    }
}

void paint_workbench(HDC dc, const RECT& area, HWND window) {
    fill_rect(dc, area, RGB(15, 20, 30));
    fill_rect(dc, RECT{0, 0, area.right, 68}, RGB(23, 31, 45));
    draw_text(dc, 24, 15, L"PIZ", RGB(105, 190, 255), 25, true);
    draw_text(dc, 82, 23, L"PHYSICS WORKBENCH", RGB(232, 239, 248), 16, true);
    const int header_status_x = area.right - 230 > 360 ? area.right - 230 : 360;
    draw_text(dc, header_status_x, 25,
              L"CPU REFERENCE  |  120 Hz  |  SPH  |  WAVE", RGB(145, 164, 188), 10, true);

    fill_rect(dc, RECT{0, ui_scale(68), panel_width(), area.bottom}, RGB(25, 33, 47));
    draw_text(dc, 24, 88, L"SIMULATION", RGB(128, 157, 190), 12, true);
    const auto& wave_field = g_simulation.wave_field();
    const wchar_t* wave_status = !wave_field.is_configured() ? L"WAVE FIELD OFF" :
        (!g_simulation.last_wave_step_succeeded() ? L"WAVE CFL ERROR" :
         (wave_field.settings().boundary_mode == piz::WaveBoundaryMode2D::fixed_zero
              ? L"WAVE FIXED EDGE" : L"WAVE REFLECTIVE EDGE"));
    draw_text(dc, 24, 105, wave_status,
              g_simulation.last_wave_step_succeeded() ? RGB(111, 190, 225) : RGB(255, 105, 115),
              8, true);
    draw_text(dc, 24, 360, L"RIGID BODIES", RGB(128, 157, 190), 11);
    draw_text(dc, 24, 378, std::to_wstring(g_simulation.rigid_bodies().size()), RGB(235, 241, 250), 16, true);
    draw_text(dc, 24, 405, L"RB / PP / PR CONTACTS", RGB(128, 157, 190), 10, true);
    draw_text(dc, 24, 423,
              std::to_wstring(g_simulation.collision_contacts().size()) + L" / " +
              std::to_wstring(g_simulation.particle_collision_contacts().size()) + L" / " +
              std::to_wstring(g_simulation.particle_rigid_collision_contacts().size()),
              RGB(235, 241, 250), 13, true);
    draw_text(dc, 24, 450, L"STATUS", RGB(128, 157, 190), 11);
    const bool collision_ok = g_simulation.last_collision_step_succeeded();
    const wchar_t* status_text = !collision_ok ? L"COLLISION ERROR" :
        (g_running ? L"RUNNING" : L"PAUSED");
    const COLORREF status_color = !collision_ok ? RGB(255, 105, 115) :
        (g_running ? RGB(95, 220, 160) : RGB(255, 195, 95));
    draw_text(dc, 24, 468, status_text, status_color, 13, true);
    draw_text(dc, 112, 450, L"PARTICLES / SPH", RGB(128, 157, 190), 10, true);
    draw_text(dc, 112, 468,
              std::to_wstring(g_simulation.particles().size()) + L" / " +
              std::to_wstring(g_simulation.sph_fluid().particles().size()),
              RGB(235, 241, 250), 12, true);
    draw_text(dc, 112, 488, L"SPH STATUS", RGB(128, 157, 190), 9, true);
    draw_text(dc, 112, 503,
              g_simulation.last_fluid_step_succeeded() ? L"READY" : L"FLUID ERROR",
              g_simulation.last_fluid_step_succeeded() ? RGB(95, 220, 160) : RGB(255, 105, 115),
              9, true);
    const auto& fluid_particles = g_simulation.sph_fluid().particles();
    double average_density = 0.0;
    for (const auto& particle : fluid_particles)
        average_density += particle.density;
    if (!fluid_particles.empty())
        average_density /= static_cast<double>(fluid_particles.size());
    wchar_t density_text[48]{};
    swprintf_s(density_text, L"%.3f", average_density);
    draw_text(dc, 112, 528, L"AVG DENSITY", RGB(128, 157, 190), 9, true);
    draw_text(dc, 112, 543, density_text, RGB(235, 241, 250), 10, true);
    draw_text(dc, 112, 562, L"SPH WALL CONTACTS", RGB(128, 157, 190), 8, true);
    draw_text(dc, 112, 576,
              std::to_wstring(g_simulation.sph_fluid().boundary_contacts().size()),
              RGB(255, 205, 105), 10, true);
    draw_text(dc, 24, 500, L"SIMULATED TIME", RGB(128, 157, 190), 11);
    draw_text(dc, 24, 518, std::to_wstring(g_simulation.simulated_time()) + L" s",
              RGB(235, 241, 250), 14, true);
    draw_text(dc, 24, 548, L"FIXED STEP", RGB(128, 157, 190), 11);
    draw_text(dc, 24, 566, L"1 / 120 s", RGB(235, 241, 250), 14, true);
    draw_text(dc, 24, 580, L"STEP / TIME LOSS", RGB(128, 157, 190), 10, true);
    draw_text(dc, 24, 598,
              std::to_wstring(g_simulation.total_steps()) + L"  /  " +
              std::to_wstring(g_simulation.dropped_time_seconds()) + L" s",
              RGB(235, 241, 250), 11, true);
    draw_text(dc, 24, 616,
              g_wave_settings_mode ? L"WAVE PARAMETERS" :
              (g_sph_settings_mode ? L"SPH PARAMETERS" : L"BODY PROPERTIES"),
              RGB(128, 157, 190), 11, true);
    if (g_wave_settings_mode) {
        draw_text(dc, 24, 635, L"GRID WIDTH", RGB(128, 157, 190), 8, true);
        draw_text(dc, 94, 635, L"GRID HEIGHT", RGB(128, 157, 190), 8, true);
        draw_text(dc, 164, 635, L"CELL SIZE", RGB(128, 157, 190), 8, true);
        draw_text(dc, 24, 688, L"WAVE SPEED", RGB(128, 157, 190), 8, true);
        draw_text(dc, 94, 688, L"DAMPING", RGB(128, 157, 190), 8, true);
    } else if (g_sph_settings_mode) {
        draw_text(dc, 24, 635, L"SMOOTH H", RGB(128, 157, 190), 8, true);
        draw_text(dc, 94, 635, L"BOUNDARY R", RGB(128, 157, 190), 8, true);
        draw_text(dc, 164, 635, L"REST DENS", RGB(128, 157, 190), 8, true);
        draw_text(dc, 24, 688, L"PRESSURE K", RGB(128, 157, 190), 8, true);
        draw_text(dc, 94, 688, L"VISCOSITY", RGB(128, 157, 190), 8, true);
    } else {
        if (g_selected_body >= 0 && static_cast<std::size_t>(g_selected_body) < g_simulation.rigid_bodies().size()) {
            draw_text(dc, 24, 635, L"Body " + std::to_wstring(g_selected_body + 1) +
                      L"  |  Edit values below", RGB(235, 241, 250), 10, true);
        } else {
            draw_text(dc, 24, 635, L"Select a body in the viewport", RGB(160, 177, 198), 10);
        }
        draw_text(dc, 24, 650, L"MASS", RGB(128, 157, 190), 9, true);
        draw_text(dc, 94, 650, L"VELOCITY X", RGB(128, 157, 190), 9, true);
        draw_text(dc, 164, 650, L"VELOCITY Y", RGB(128, 157, 190), 9, true);
    }

    RECT viewport{panel_width() + ui_scale(1), ui_scale(69), area.right - ui_scale(18), area.bottom - ui_scale(18)};
    fill_rect(dc, viewport, RGB(10, 15, 23));
    HBRUSH border = CreateSolidBrush(RGB(48, 62, 82));
    FrameRect(dc, &viewport, border);
    DeleteObject(border);
    draw_text(dc, viewport.left + 20, viewport.top + 16,
              L"SIM VIEW  |  WHEEL: ZOOM  MIDDLE DRAG: PAN  P: PULSE  B: EDGE  SHIFT-CLICK: SOURCE",
              RGB(155, 178, 207), 10, true);

    double origin_x = 0.0, origin_y = 0.0;
    camera_screen_origin(viewport, origin_x, origin_y);
    const int center_x = static_cast<int>(std::lround(origin_x));
    const int center_y = static_cast<int>(std::lround(origin_y));
    const double scale = g_zoom;

    HPEN grid_pen = CreatePen(PS_SOLID, 1, RGB(28, 39, 54));
    HGDIOBJ old_pen = SelectObject(dc, grid_pen);
    const int grid_spacing = static_cast<int>(std::clamp(std::round(g_zoom), 12.0, 128.0));
    const int grid_origin_x = ((center_x % grid_spacing) + grid_spacing) % grid_spacing;
    const int grid_origin_y = ((center_y % grid_spacing) + grid_spacing) % grid_spacing;
    for (int x = viewport.left + grid_origin_x; x < viewport.right; x += grid_spacing) {
        MoveToEx(dc, x, viewport.top + 42, nullptr);
        LineTo(dc, x, viewport.bottom);
    }
    for (int y = viewport.top + grid_origin_y; y < viewport.bottom; y += grid_spacing) {
        MoveToEx(dc, viewport.left, y, nullptr);
        LineTo(dc, viewport.right, y);
    }
    SelectObject(dc, old_pen);
    DeleteObject(grid_pen);

    HPEN axis_pen = CreatePen(PS_SOLID, 1, RGB(67, 84, 108));
    old_pen = SelectObject(dc, axis_pen);
    MoveToEx(dc, center_x, viewport.top + 42, nullptr);
    LineTo(dc, center_x, viewport.bottom);
    MoveToEx(dc, viewport.left, center_y, nullptr);
    LineTo(dc, viewport.right, center_y);
    SelectObject(dc, old_pen);
    DeleteObject(axis_pen);

    const int saved = SaveDC(dc);
    IntersectClipRect(dc, viewport.left + 1, viewport.top + 42,
                      viewport.right - 1, viewport.bottom - 1);

    // Draw active wave cells as a signed heat field. Sampling stride is
    // increased for large grids and distant zoom levels to bound GDI work.
    const auto& wave = g_simulation.wave_field();
    if (wave.is_configured() && wave.has_activity() &&
        wave.maximum_absolute_displacement() > 0.0) {
        const auto& wave_settings = wave.settings();
        const std::size_t wave_width = wave_settings.width;
        const std::size_t wave_height = wave_settings.height;
        const std::size_t nodes = wave.node_count();
        const double pixels_per_cell = wave_settings.cell_spacing * scale;
        const std::size_t pixel_stride = static_cast<std::size_t>(
            std::max(1.0, std::ceil(3.0 / std::max(pixels_per_cell, 1e-6))));
        const std::size_t budget_stride = static_cast<std::size_t>(
            std::max(1.0, std::ceil(std::sqrt(static_cast<double>(nodes) / 10000.0))));
        const std::size_t stride = std::max(pixel_stride, budget_stride);
        const int cell_pixels = std::max(1, static_cast<int>(std::lround(
            wave_settings.cell_spacing * static_cast<double>(stride) * scale)));
        constexpr std::array<COLORREF, 9> wave_colors{
            RGB(37, 91, 163), RGB(44, 126, 196), RGB(60, 165, 207),
            RGB(80, 177, 190), RGB(91, 111, 139),
            RGB(208, 153, 91), RGB(231, 119, 72), RGB(244, 91, 71),
            RGB(255, 67, 92)};
        std::array<HBRUSH, wave_colors.size()> wave_brushes{};
        for (std::size_t i = 0; i < wave_colors.size(); ++i)
            wave_brushes[i] = CreateSolidBrush(wave_colors[i]);
        HGDIOBJ old_wave_pen = SelectObject(dc, GetStockObject(NULL_PEN));

        const double origin_x =
            -0.5 * static_cast<double>(wave_width - 1) * wave_settings.cell_spacing;
        const double center_y_world = 2.5;
        const double top_y_world =
            center_y_world + 0.5 * static_cast<double>(wave_height - 1) *
                wave_settings.cell_spacing;
        const auto& field = wave.displacements();
        const double maximum = wave.maximum_absolute_displacement();
        for (std::size_t y = 0; y < wave_height; y += stride) {
            const double world_y =
                top_y_world - static_cast<double>(y) * wave_settings.cell_spacing;
            const int screen_y = center_y -
                static_cast<int>(std::lround(world_y * scale));
            for (std::size_t x = 0; x < wave_width; x += stride) {
                const double value = field[y * wave_width + x];
                const double normalized = std::clamp(value / maximum, -1.0, 1.0);
                if (std::abs(normalized) < 0.025) continue;
                const int palette_index = std::clamp(
                    static_cast<int>(std::lround((normalized + 1.0) * 4.0)),
                    0, static_cast<int>(wave_colors.size() - 1));
                const double world_x =
                    origin_x + static_cast<double>(x) * wave_settings.cell_spacing;
                const int screen_x = center_x +
                    static_cast<int>(std::lround(world_x * scale));
                HGDIOBJ old_wave_brush =
                    SelectObject(dc, wave_brushes[static_cast<std::size_t>(palette_index)]);
                Rectangle(dc, screen_x, screen_y,
                          screen_x + cell_pixels + 1, screen_y + cell_pixels + 1);
                SelectObject(dc, old_wave_brush);
            }
        }
        SelectObject(dc, old_wave_pen);
        for (auto brush : wave_brushes) DeleteObject(brush);
    }

    // Render SPH density as a compact five-band palette. This gives immediate
    // visual feedback for compression without allocating a brush per particle.
    const auto& fluid_render_particles = g_simulation.sph_fluid().particles();
    double maximum_density = 0.0;
    for (const auto& particle : fluid_render_particles)
        maximum_density = std::max(maximum_density, particle.density);
    constexpr std::array<COLORREF, 5> fluid_colors{
        RGB(48, 112, 155), RGB(52, 157, 172), RGB(71, 184, 151),
        RGB(164, 190, 91), RGB(236, 177, 82)};
    std::array<HBRUSH, fluid_colors.size()> fluid_brushes{};
    std::array<HPEN, fluid_colors.size()> fluid_pens{};
    for (std::size_t i = 0; i < fluid_colors.size(); ++i) {
        fluid_brushes[i] = CreateSolidBrush(fluid_colors[i]);
        fluid_pens[i] = CreatePen(PS_SOLID, 1, RGB(188, 226, 221));
    }
    const int fluid_radius = static_cast<int>(
        std::lround(std::clamp(
            g_simulation.sph_fluid().settings().boundary_particle_radius * scale,
            3.0, 14.0)));
    for (const auto& particle : fluid_render_particles) {
        const int x = center_x + static_cast<int>(particle.position.x * scale);
        const int y = center_y - static_cast<int>(particle.position.y * scale);
        const double normalized_density = maximum_density > 0.0
            ? std::clamp(particle.density / maximum_density, 0.0, 1.0) : 0.0;
        const std::size_t color_index = std::min(
            static_cast<std::size_t>(normalized_density * 4.999),
            fluid_colors.size() - 1);
        HGDIOBJ old_brush = SelectObject(dc, fluid_brushes[color_index]);
        HGDIOBJ old_pen = SelectObject(dc, fluid_pens[color_index]);
        Ellipse(dc, x - fluid_radius, y - fluid_radius,
                x + fluid_radius, y + fluid_radius);
        SelectObject(dc, old_pen);
        SelectObject(dc, old_brush);
    }
    for (std::size_t i = 0; i < fluid_colors.size(); ++i) {
        DeleteObject(fluid_pens[i]);
        DeleteObject(fluid_brushes[i]);
    }

    // Gold contact rings distinguish SPH-to-rigid boundary impacts.
    HPEN fluid_contact_pen = CreatePen(PS_SOLID, 2, RGB(255, 205, 105));
    HGDIOBJ old_fluid_contact_pen = SelectObject(dc, fluid_contact_pen);
    for (const auto& contact : g_simulation.sph_fluid().boundary_contacts()) {
        const int x = center_x + static_cast<int>(contact.point.x * scale);
        const int y = center_y - static_cast<int>(contact.point.y * scale);
        const int nx = x + static_cast<int>(contact.normal.x * 0.30 * scale);
        const int ny = y - static_cast<int>(contact.normal.y * 0.30 * scale);
        Ellipse(dc, x - 5, y - 5, x + 5, y + 5);
        MoveToEx(dc, x, y, nullptr);
        LineTo(dc, nx, ny);
    }
    SelectObject(dc, old_fluid_contact_pen);
    DeleteObject(fluid_contact_pen);

    HBRUSH particle_brush = CreateSolidBrush(RGB(70, 174, 255));
    HBRUSH old_brush = static_cast<HBRUSH>(SelectObject(dc, particle_brush));
    HPEN particle_pen = CreatePen(PS_SOLID, 1, RGB(155, 215, 255));
    old_pen = SelectObject(dc, particle_pen);
    for (const auto& particle : g_simulation.particles()) {
        const int x = center_x + static_cast<int>(particle.position.x * scale);
        const int y = center_y - static_cast<int>(particle.position.y * scale);
        const int radius = static_cast<int>(std::lround(
            std::clamp(particle.radius * scale, 3.0, 24.0)));
        Ellipse(dc, x - radius, y - radius, x + radius, y + radius);
    }

    // Particle-circle contacts use a distinct cyan marker from rigid-body contacts.
    HPEN particle_contact_pen = CreatePen(PS_SOLID, 2, RGB(91, 225, 190));
    HGDIOBJ old_particle_contact_pen = SelectObject(dc, particle_contact_pen);
    HBRUSH particle_contact_brush = CreateSolidBrush(RGB(91, 225, 190));
    HGDIOBJ old_particle_contact_brush =
        SelectObject(dc, particle_contact_brush);
    for (const auto& contact : g_simulation.particle_collision_contacts()) {
        const int x = center_x + static_cast<int>(contact.point.x * scale);
        const int y = center_y - static_cast<int>(contact.point.y * scale);
        const int nx = x + static_cast<int>(contact.normal.x * 0.35 * scale);
        const int ny = y - static_cast<int>(contact.normal.y * 0.35 * scale);
        MoveToEx(dc, x, y, nullptr);
        LineTo(dc, nx, ny);
        Ellipse(dc, x - 4, y - 4, x + 4, y + 4);
        Ellipse(dc, nx - 2, ny - 2, nx + 2, ny + 2);
    }

    for (const auto& contact : g_simulation.particle_rigid_collision_contacts()) {
        const int x = center_x + static_cast<int>(contact.point.x * scale);
        const int y = center_y - static_cast<int>(contact.point.y * scale);
        const int nx = x + static_cast<int>(contact.normal.x * 0.35 * scale);
        const int ny = y - static_cast<int>(contact.normal.y * 0.35 * scale);
        MoveToEx(dc, x, y, nullptr);
        LineTo(dc, nx, ny);
        Ellipse(dc, x - 4, y - 4, x + 4, y + 4);
        Ellipse(dc, nx - 2, ny - 2, nx + 2, ny + 2);
    }
    SelectObject(dc, old_particle_contact_brush);
    SelectObject(dc, old_particle_contact_pen);
    DeleteObject(particle_contact_brush);
    DeleteObject(particle_contact_pen);

    SelectObject(dc, old_pen);
    SelectObject(dc, old_brush);
    DeleteObject(particle_pen);
    DeleteObject(particle_brush);
    RestoreDC(dc, saved);

    // Render the actual oriented boxes used by the SAT narrowphase.
    const int body_saved = SaveDC(dc);
    IntersectClipRect(dc, viewport.left + 1, viewport.top + 42,
                      viewport.right - 1, viewport.bottom - 1);
    for (std::size_t i = 0; i < g_simulation.rigid_bodies().size(); ++i) {
        const auto& body = g_simulation.rigid_bodies()[i];
        const auto half = g_simulation.rigid_body_half_extents()[i];
        const double c = std::cos(body.angle_radians);
        const double sn = std::sin(body.angle_radians);
        const int x = center_x + static_cast<int>(body.position.x * scale);
        const int y = center_y - static_cast<int>(body.position.y * scale);
        const double local_x[4] = {-half.x, half.x, half.x, -half.x};
        const double local_y[4] = {-half.y, -half.y, half.y, half.y};
        POINT corners[4]{};
        for (int corner = 0; corner < 4; ++corner) {
            const double world_x = body.position.x + c * local_x[corner] - sn * local_y[corner];
            const double world_y = body.position.y + sn * local_x[corner] + c * local_y[corner];
            corners[corner] = {
                center_x + static_cast<LONG>(world_x * scale),
                center_y - static_cast<LONG>(world_y * scale)
            };
        }
        const bool selected = static_cast<int>(i) == g_selected_body;
        HBRUSH brush = CreateSolidBrush(body.is_static ? RGB(91, 111, 139) : RGB(184, 112, 57));
        HPEN pen = CreatePen(PS_SOLID, selected ? 3 : 1,
                             selected ? RGB(100, 245, 190) :
                             (body.is_static ? RGB(175, 195, 220) : RGB(255, 190, 112)));
        HGDIOBJ old_b = SelectObject(dc, brush);
        HGDIOBJ old_p = SelectObject(dc, pen);
        Polygon(dc, corners, 4);
        // Local X axis indicator makes angular orientation immediately readable.
        MoveToEx(dc, x, y, nullptr);
        LineTo(dc, x + static_cast<int>(c * half.x * scale),
               y - static_cast<int>(sn * half.x * scale));
        SelectObject(dc, old_p);
        SelectObject(dc, old_b);
        DeleteObject(pen);
        DeleteObject(brush);
    }

    // Contact points and outward normal vectors are drawn independently.
    HPEN normal_pen = CreatePen(PS_SOLID, 2, RGB(255, 130, 145));
    HGDIOBJ old_normal_pen = SelectObject(dc, normal_pen);
    HBRUSH contact_brush = CreateSolidBrush(RGB(255, 82, 105));
    HGDIOBJ old_contact_brush = SelectObject(dc, contact_brush);
    HPEN contact_pen = CreatePen(PS_SOLID, 1, RGB(255, 220, 225));
    HGDIOBJ old_contact_pen = SelectObject(dc, contact_pen);
    for (const auto& contact : g_simulation.collision_contacts()) {
        const int x = center_x + static_cast<int>(contact.manifold.point.x * scale);
        const int y = center_y - static_cast<int>(contact.manifold.point.y * scale);
        const int nx = x + static_cast<int>(contact.manifold.normal.x * 0.65 * scale);
        const int ny = y - static_cast<int>(contact.manifold.normal.y * 0.65 * scale);
        SelectObject(dc, normal_pen);
        MoveToEx(dc, x, y, nullptr);
        LineTo(dc, nx, ny);
        Ellipse(dc, nx - 3, ny - 3, nx + 3, ny + 3);
        SelectObject(dc, contact_pen);
        Ellipse(dc, x - 5, y - 5, x + 5, y + 5);
    }
    SelectObject(dc, old_contact_pen);
    SelectObject(dc, old_contact_brush);
    SelectObject(dc, old_normal_pen);
    DeleteObject(contact_pen);
    DeleteObject(contact_brush);
    DeleteObject(normal_pen);
    RestoreDC(dc, body_saved);

    draw_text(dc, viewport.left + 20, viewport.bottom - 30,
              L"Gravity: (0, -9.80665 m/s^2)    |    Space: Play / Pause",
              RGB(112, 135, 163), 11);
    paint_performance_overlay(dc, viewport);
}

LRESULT CALLBACK window_proc(HWND window, UINT message, WPARAM wparam, LPARAM lparam) {
    switch (message) {
    case WM_CREATE:
        seed_scene();
        g_start_button = CreateWindowExW(0, L"BUTTON", L"Pause simulation",
            WS_CHILD | WS_VISIBLE | BS_PUSHBUTTON, 0, 0, 0, 0,
            window, reinterpret_cast<HMENU>(static_cast<INT_PTR>(kStartButton)), nullptr, nullptr);
        g_step_button = CreateWindowExW(0, L"BUTTON", L"Step once",
            WS_CHILD | WS_VISIBLE | BS_PUSHBUTTON, 0, 0, 0, 0,
            window, reinterpret_cast<HMENU>(static_cast<INT_PTR>(kStepButton)), nullptr, nullptr);
        g_reset_button = CreateWindowExW(0, L"BUTTON", L"Reset scene",
            WS_CHILD | WS_VISIBLE | BS_PUSHBUTTON, 0, 0, 0, 0,
            window, reinterpret_cast<HMENU>(static_cast<INT_PTR>(kResetButton)), nullptr, nullptr);
        g_spawn_button = CreateWindowExW(0, L"BUTTON", L"Add 100 particles",
            WS_CHILD | WS_VISIBLE | BS_PUSHBUTTON, 0, 0, 0, 0,
            window, reinterpret_cast<HMENU>(static_cast<INT_PTR>(kSpawnButton)), nullptr, nullptr);
        g_add_body_button = CreateWindowExW(0, L"BUTTON", L"Add rigid body",
            WS_CHILD | WS_VISIBLE | BS_PUSHBUTTON, 0, 0, 0, 0,
            window, reinterpret_cast<HMENU>(static_cast<INT_PTR>(kAddBodyButton)), nullptr, nullptr);
        g_add_fluid_button = CreateWindowExW(0, L"BUTTON", L"Add SPH",
            WS_CHILD | WS_VISIBLE | BS_PUSHBUTTON, 0, 0, 0, 0,
            window, reinterpret_cast<HMENU>(static_cast<INT_PTR>(kAddFluidButton)), nullptr, nullptr);
        g_wave_pulse_button = CreateWindowExW(0, L"BUTTON", L"Wave pulse",
            WS_CHILD | WS_VISIBLE | BS_PUSHBUTTON, 0, 0, 0, 0,
            window, reinterpret_cast<HMENU>(static_cast<INT_PTR>(kWavePulseButton)), nullptr, nullptr);
        g_mass_edit = CreateWindowExW(WS_EX_CLIENTEDGE, L"EDIT", L"", WS_CHILD | WS_TABSTOP | ES_AUTOHSCROLL | ES_RIGHT,
            0, 0, 0, 0, window, reinterpret_cast<HMENU>(static_cast<INT_PTR>(kMassEdit)), nullptr, nullptr);
        g_velocity_x_edit = CreateWindowExW(WS_EX_CLIENTEDGE, L"EDIT", L"", WS_CHILD | WS_TABSTOP | ES_AUTOHSCROLL | ES_RIGHT,
            0, 0, 0, 0, window, reinterpret_cast<HMENU>(static_cast<INT_PTR>(kVelocityXEdit)), nullptr, nullptr);
        g_velocity_y_edit = CreateWindowExW(WS_EX_CLIENTEDGE, L"EDIT", L"", WS_CHILD | WS_TABSTOP | ES_AUTOHSCROLL | ES_RIGHT,
            0, 0, 0, 0, window, reinterpret_cast<HMENU>(static_cast<INT_PTR>(kVelocityYEdit)), nullptr, nullptr);
        g_apply_properties_button = CreateWindowExW(0, L"BUTTON", L"Apply values", WS_CHILD | WS_TABSTOP | BS_PUSHBUTTON,
            0, 0, 0, 0, window, reinterpret_cast<HMENU>(static_cast<INT_PTR>(kApplyPropertiesButton)), nullptr, nullptr);
        g_static_toggle_button = CreateWindowExW(0, L"BUTTON", L"Make static", WS_CHILD | WS_TABSTOP | BS_PUSHBUTTON,
            0, 0, 0, 0, window, reinterpret_cast<HMENU>(static_cast<INT_PTR>(kStaticToggleButton)), nullptr, nullptr);
        g_sph_settings_button = CreateWindowExW(0, L"BUTTON", L"SPH settings",
            WS_CHILD | WS_VISIBLE | BS_PUSHBUTTON, 0, 0, 0, 0,
            window, reinterpret_cast<HMENU>(static_cast<INT_PTR>(kSphSettingsButton)), nullptr, nullptr);
        g_wave_settings_button = CreateWindowExW(0, L"BUTTON", L"Wave settings",
            WS_CHILD | WS_VISIBLE | BS_PUSHBUTTON, 0, 0, 0, 0,
            window, reinterpret_cast<HMENU>(static_cast<INT_PTR>(kWaveSettingsButton)), nullptr, nullptr);
        g_sph_pressure_edit = CreateWindowExW(WS_EX_CLIENTEDGE, L"EDIT", L"",
            WS_CHILD | WS_TABSTOP | ES_AUTOHSCROLL | ES_RIGHT,
            0, 0, 0, 0, window, reinterpret_cast<HMENU>(static_cast<INT_PTR>(kSphPressureEdit)), nullptr, nullptr);
        g_sph_viscosity_edit = CreateWindowExW(WS_EX_CLIENTEDGE, L"EDIT", L"",
            WS_CHILD | WS_TABSTOP | ES_AUTOHSCROLL | ES_RIGHT,
            0, 0, 0, 0, window, reinterpret_cast<HMENU>(static_cast<INT_PTR>(kSphViscosityEdit)), nullptr, nullptr);
        for (HWND control : {g_start_button, g_step_button, g_reset_button, g_spawn_button,
                             g_add_body_button, g_add_fluid_button, g_sph_settings_button,
                             g_wave_settings_button, g_wave_pulse_button,
                             g_apply_properties_button, g_static_toggle_button})
            set_button_font(control);
        for (HWND control : {g_mass_edit, g_velocity_x_edit, g_velocity_y_edit,
                             g_sph_pressure_edit, g_sph_viscosity_edit})
            SendMessageW(control, WM_SETFONT, reinterpret_cast<WPARAM>(GetStockObject(DEFAULT_GUI_FONT)), TRUE);
        layout_controls(window);
        refresh_property_controls();
        SetTimer(window, kTimerId, 16, nullptr);
        return 0;
    case WM_SIZE:
        layout_controls(window);
        InvalidateRect(window, nullptr, FALSE);
        return 0;
    case WM_GETMINMAXINFO: {
        auto* limits = reinterpret_cast<MINMAXINFO*>(lparam);
        limits->ptMinTrackSize.x = ui_scale(1000);
        limits->ptMinTrackSize.y = ui_scale(820);
        return 0;
    }
    case WM_DPICHANGED: {
        clear_font_cache();
        g_dpi = HIWORD(wparam);
        const auto* suggested = reinterpret_cast<const RECT*>(lparam);
        SetWindowPos(window, nullptr, suggested->left, suggested->top,
                     suggested->right - suggested->left, suggested->bottom - suggested->top,
                     SWP_NOZORDER | SWP_NOACTIVATE);
        layout_controls(window);
        InvalidateRect(window, nullptr, TRUE);
        return 0;
    }
    case WM_COMMAND:
        switch (LOWORD(wparam)) {
        case kStartButton:
            g_running = !g_running;
            SetWindowTextW(g_start_button, g_running ? L"Pause simulation" : L"Resume simulation");
            break;
        case kStepButton:
            g_simulation.step();
            break;
        case kResetButton:
            seed_scene();
            g_body_serial = 0;
            g_selected_body = -1;
            refresh_property_controls();
            break;
        case kSpawnButton:
            add_particles(100);
            break;
        case kAddBodyButton:
            add_rigid_body();
            break;
        case kAddFluidButton:
            add_sph_fluid_cluster();
            break;
        case kWavePulseButton:
            if (!add_wave_impulse())
                MessageBoxW(window, L"Unable to configure or excite the wave field.",
                            L"Wave field", MB_OK | MB_ICONWARNING);
            break;
        case kSphSettingsButton:
            g_sph_settings_mode = !g_sph_settings_mode;
            g_wave_settings_mode = false;
            refresh_property_controls();
            break;
        case kWaveSettingsButton:
            g_wave_settings_mode = !g_wave_settings_mode;
            g_sph_settings_mode = false;
            refresh_property_controls();
            break;
        case kApplyPropertiesButton: {
            if (g_wave_settings_mode) {
                double width_value = 0.0;
                double height_value = 0.0;
                double cell_spacing = 0.0;
                double wave_speed = 0.0;
                double damping = 0.0;
                if (read_finite_edit(g_mass_edit, width_value) &&
                    read_finite_edit(g_velocity_x_edit, height_value) &&
                    read_finite_edit(g_velocity_y_edit, cell_spacing) &&
                    read_finite_edit(g_sph_pressure_edit, wave_speed) &&
                    read_finite_edit(g_sph_viscosity_edit, damping) &&
                    std::floor(width_value) == width_value &&
                    std::floor(height_value) == height_value &&
                    width_value >= 3.0 && width_value <= 1024.0 &&
                    height_value >= 3.0 && height_value <= 1024.0 &&
                    width_value * height_value <= 1048576.0) {
                    auto settings = g_simulation.wave_field().settings();
                    settings.width = static_cast<std::size_t>(width_value);
                    settings.height = static_cast<std::size_t>(height_value);
                    settings.cell_spacing = cell_spacing;
                    settings.wave_speed = wave_speed;
                    settings.damping = damping;
                    if (g_simulation.wave_field().configure(settings)) {
                        refresh_property_controls();
                    } else {
                        MessageBoxW(window,
                            L"Wave grid must be at least 3x3 (maximum 1,048,576 nodes), cell spacing and speed must be positive, and damping must be non-negative. Reconfiguring clears the active wave.",
                            L"Invalid wave settings", MB_OK | MB_ICONWARNING);
                    }
                } else {
                    MessageBoxW(window,
                        L"Enter integer grid dimensions and finite values for cell spacing, wave speed and damping.",
                        L"Invalid wave settings", MB_OK | MB_ICONWARNING);
                }
                break;
            }
            if (g_sph_settings_mode) {
                double smoothing_length = 0.0;
                double boundary_radius = 0.0;
                double rest_density = 0.0;
                double pressure_stiffness = 0.0;
                double viscosity = 0.0;
                if (read_finite_edit(g_mass_edit, smoothing_length) &&
                    read_finite_edit(g_velocity_x_edit, boundary_radius) &&
                    read_finite_edit(g_velocity_y_edit, rest_density) &&
                    read_finite_edit(g_sph_pressure_edit, pressure_stiffness) &&
                    read_finite_edit(g_sph_viscosity_edit, viscosity)) {
                    auto settings = g_simulation.sph_fluid().settings();
                    settings.smoothing_length = smoothing_length;
                    settings.boundary_particle_radius = boundary_radius;
                    settings.rest_density = rest_density;
                    settings.pressure_stiffness = pressure_stiffness;
                    settings.viscosity = viscosity;
                    if (g_simulation.sph_fluid().set_settings(settings)) {
                        refresh_property_controls();
                    } else {
                        MessageBoxW(window,
                            L"SPH settings require positive smoothing length, boundary radius and rest density; pressure and viscosity must be non-negative.",
                            L"Invalid SPH settings", MB_OK | MB_ICONWARNING);
                    }
                } else {
                    MessageBoxW(window, L"Enter finite numeric values for every SPH parameter.",
                                L"Invalid SPH settings", MB_OK | MB_ICONWARNING);
                }
                break;
            }
            if (g_selected_body < 0 ||
                static_cast<std::size_t>(g_selected_body) >= g_simulation.rigid_bodies().size()) break;
            double mass = 0.0, velocity_x = 0.0, velocity_y = 0.0;
            if (read_finite_edit(g_mass_edit, mass) && mass > 0.0 && mass <= 1.0e9 &&
                read_finite_edit(g_velocity_x_edit, velocity_x) &&
                read_finite_edit(g_velocity_y_edit, velocity_y) &&
                std::abs(velocity_x) <= 1.0e6 && std::abs(velocity_y) <= 1.0e6) {
                auto& body = g_simulation.rigid_bodies()[static_cast<std::size_t>(g_selected_body)];
                const double inertia_ratio = body.mass > 0.0 ? mass / body.mass : 1.0;
                body.mass = mass;
                body.moment_of_inertia = std::max(1.0e-6, body.moment_of_inertia * inertia_ratio);
                body.velocity = {velocity_x, velocity_y};
                refresh_property_controls();
            } else {
                MessageBoxW(window, L"Enter a positive mass and finite velocity values within the supported range.",
                            L"Invalid body properties", MB_OK | MB_ICONWARNING);
            }
            break;
        }
        case kStaticToggleButton:
            if (g_sph_settings_mode || g_wave_settings_mode) break;
            if (g_selected_body >= 0 &&
                static_cast<std::size_t>(g_selected_body) < g_simulation.rigid_bodies().size()) {
                auto& body = g_simulation.rigid_bodies()[static_cast<std::size_t>(g_selected_body)];
                body.is_static = !body.is_static;
                refresh_property_controls();
            }
            break;
        default:
            return 0;
        }
        InvalidateRect(window, nullptr, FALSE);
        return 0;
    case WM_MBUTTONDOWN:
        g_panning = true;
        g_last_pan_point = POINT{GET_X_LPARAM(lparam), GET_Y_LPARAM(lparam)};
        SetCapture(window);
        return 0;
    case WM_MOUSEMOVE:
        if (g_panning) {
            const int x = GET_X_LPARAM(lparam), y = GET_Y_LPARAM(lparam);
            g_camera_center.x -= static_cast<double>(x - g_last_pan_point.x) / g_zoom;
            g_camera_center.y += static_cast<double>(y - g_last_pan_point.y) / g_zoom;
            g_last_pan_point = POINT{x, y};
            InvalidateRect(window, nullptr, FALSE);
        }
        return 0;
    case WM_MBUTTONUP:
        if (g_panning) { g_panning = false; ReleaseCapture(); }
        return 0;
    case WM_CAPTURECHANGED:
        g_panning = false;
        return 0;
    case WM_MOUSEWHEEL: {
        POINT cursor{GET_X_LPARAM(lparam), GET_Y_LPARAM(lparam)};
        ScreenToClient(window, &cursor);
        const RECT viewport = simulation_viewport(window);
        if (cursor.x < viewport.left || cursor.x >= viewport.right ||
            cursor.y < viewport.top + 42 || cursor.y >= viewport.bottom) return 0;
        const auto anchor = screen_to_world(viewport, cursor.x, cursor.y);
        const double factor = std::pow(1.15, static_cast<double>(GET_WHEEL_DELTA_WPARAM(wparam)) / WHEEL_DELTA);
        g_zoom = std::clamp(g_zoom * factor, 6.0, 180.0);
        const double base_x = static_cast<double>(viewport.left + (viewport.right - viewport.left) / 2);
        const double base_y = static_cast<double>(viewport.bottom - 54);
        g_camera_center.x = anchor.x - (static_cast<double>(cursor.x) - base_x) / g_zoom;
        g_camera_center.y = anchor.y + (static_cast<double>(cursor.y) - base_y) / g_zoom;
        InvalidateRect(window, nullptr, FALSE);
        return 0;
    }
    case WM_LBUTTONDOWN: {
        const RECT viewport = simulation_viewport(window);
        const int click_x = GET_X_LPARAM(lparam);
        const int click_y = GET_Y_LPARAM(lparam);
        if (click_x < viewport.left || click_x >= viewport.right ||
            click_y < viewport.top + 42 || click_y >= viewport.bottom)
            return 0;
        const auto world = screen_to_world(viewport, click_x, click_y);
        if ((GetKeyState(VK_SHIFT) & 0x8000) != 0) {
            (void)add_wave_impulse_at_world(world);
            InvalidateRect(window, nullptr, FALSE);
            return 0;
        }
        const double wx = world.x;
        const double wy = world.y;
        g_selected_body = -1;
        double best = 0.0;
        for (std::size_t i = 0; i < g_simulation.rigid_bodies().size(); ++i) {
            const auto& body = g_simulation.rigid_bodies()[i];
            const auto half = g_simulation.rigid_body_half_extents()[i];
            const double c = std::cos(body.angle_radians);
            const double sn = std::sin(body.angle_radians);
            const double dx = wx - body.position.x;
            const double dy = wy - body.position.y;
            const double local_x = c * dx + sn * dy;
            const double local_y = -sn * dx + c * dy;
            if (std::abs(local_x) <= half.x && std::abs(local_y) <= half.y) {
                const double distance = (wx - body.position.x) * (wx - body.position.x) +
                                        (wy - body.position.y) * (wy - body.position.y);
                if (g_selected_body < 0 || distance < best) {
                    g_selected_body = static_cast<int>(i);
                    best = distance;
                }
            }
        }
        refresh_property_controls();
        InvalidateRect(window, nullptr, FALSE);
        return 0;
    }
    case WM_KEYDOWN:
        if (wparam == 'B') {
            if (!toggle_wave_boundary_mode())
                MessageBoxW(window, L"Unable to change wave boundary mode.",
                            L"Wave field", MB_OK | MB_ICONWARNING);
            InvalidateRect(window, nullptr, FALSE);
            return 0;
        }
        if (wparam == 'P') {
            if (!add_wave_impulse())
                MessageBoxW(window, L"Unable to configure or excite the wave field.",
                            L"Wave field", MB_OK | MB_ICONWARNING);
            InvalidateRect(window, nullptr, FALSE);
            return 0;
        }
        if (g_selected_body >= 0 &&
            static_cast<std::size_t>(g_selected_body) < g_simulation.rigid_bodies().size()) {
            auto& body = g_simulation.rigid_bodies()[static_cast<std::size_t>(g_selected_body)];
            if (wparam == VK_LEFT) body.velocity.x -= 0.25;
            else if (wparam == VK_RIGHT) body.velocity.x += 0.25;
            else if (wparam == VK_UP) body.velocity.y += 0.25;
            else if (wparam == VK_DOWN) body.velocity.y -= 0.25;
            else if (wparam == VK_OEM_PLUS || wparam == VK_ADD) body.mass += 0.5;
            else if (wparam == VK_OEM_MINUS || wparam == VK_SUBTRACT)
                body.mass = body.mass > 0.5 ? body.mass - 0.5 : 0.5;
            else if (wparam == 'S') body.is_static = !body.is_static;
            else if (wparam == VK_SPACE) {
                g_running = !g_running;
                SetWindowTextW(g_start_button, g_running ? L"Pause simulation" : L"Resume simulation");
            } else break;
            InvalidateRect(window, nullptr, FALSE);
            return 0;
        }
        if (wparam == VK_SPACE) {
            g_running = !g_running;
            SetWindowTextW(g_start_button, g_running ? L"Pause simulation" : L"Resume simulation");
            InvalidateRect(window, nullptr, FALSE);
            return 0;
        }
        break;
    case WM_TIMER:
        if (g_running) {
            const auto step_start = std::chrono::steady_clock::now();
            g_simulation.advance(1.0 / 60.0);
            const auto step_end = std::chrono::steady_clock::now();
            g_last_step_time_ms =
                std::chrono::duration<double, std::milli>(
                    step_end - step_start).count();
            g_step_time_history[g_step_time_write] = g_last_step_time_ms;
            g_step_time_write = (g_step_time_write + 1) % kStepHistorySize;
            g_step_time_count = std::min(g_step_time_count + 1, kStepHistorySize);
            InvalidateRect(window, nullptr, FALSE);
        }
        return 0;
    case WM_ERASEBKGND:
        return 1;
    case WM_PAINT: {
        PAINTSTRUCT paint{};
        HDC target = BeginPaint(window, &paint);
        RECT area{};
        GetClientRect(window, &area);
        const int width = area.right > 1 ? area.right : 1;
        const int height = area.bottom > 1 ? area.bottom : 1;
        HDC buffer = CreateCompatibleDC(target);
        HBITMAP bitmap = CreateCompatibleBitmap(target, width, height);
        HGDIOBJ old_bitmap = SelectObject(buffer, bitmap);
        paint_workbench(buffer, area, window);
        BitBlt(target, 0, 0, width, height, buffer, 0, 0, SRCCOPY);
        SelectObject(buffer, old_bitmap);
        DeleteObject(bitmap);
        DeleteDC(buffer);
        EndPaint(window, &paint);
        return 0;
    }
    case WM_DESTROY:
        KillTimer(window, kTimerId);
        clear_font_cache();
        PostQuitMessage(0);
        return 0;
    default:
        return DefWindowProcW(window, message, wparam, lparam);
    }
    return DefWindowProcW(window, message, wparam, lparam);
}
} // namespace

int WINAPI wWinMain(HINSTANCE instance, HINSTANCE, PWSTR, int show_command) {
    using SetDpiContextFn = BOOL(WINAPI*)(DPI_AWARENESS_CONTEXT);
    if (HMODULE user32 = GetModuleHandleW(L"user32.dll")) {
        auto set_dpi = reinterpret_cast<SetDpiContextFn>(GetProcAddress(user32, "SetProcessDpiAwarenessContext"));
        if (set_dpi) set_dpi(DPI_AWARENESS_CONTEXT_PER_MONITOR_AWARE_V2);
        else SetProcessDPIAware();
    }
    WNDCLASSEXW window_class{};
    window_class.cbSize = sizeof(window_class);
    window_class.lpfnWndProc = window_proc;
    window_class.hInstance = instance;
    window_class.hCursor = LoadCursorW(nullptr, IDC_ARROW);
    window_class.hbrBackground = reinterpret_cast<HBRUSH>(COLOR_WINDOW + 1);
    window_class.lpszClassName = kWindowClass;
    if (!RegisterClassExW(&window_class)) return 1;

    HWND window = CreateWindowExW(0, kWindowClass, L"PIZ Physics Workbench",
        WS_OVERLAPPEDWINDOW, CW_USEDEFAULT, CW_USEDEFAULT, 1280, 820,
        nullptr, nullptr, instance, nullptr);
    if (!window) return 1;
    g_dpi = GetDpiForWindow(window);
    ShowWindow(window, show_command);
    UpdateWindow(window);

    MSG message{};
    while (GetMessageW(&message, nullptr, 0, 0) > 0) {
        TranslateMessage(&message);
        DispatchMessageW(&message);
    }
    return static_cast<int>(message.wParam);
}
