#include "engine/simulation.hpp"

#include <windows.h>
#include <string>

namespace {
constexpr wchar_t kWindowClass[] = L"PIZPhysicsWorkbench";
piz::Simulation g_simulation;

LRESULT CALLBACK window_proc(HWND window, UINT message, WPARAM wparam, LPARAM lparam) {
    switch (message) {
    case WM_CREATE:
        g_simulation.add_particle();
        SetTimer(window, 1, 16, nullptr);
        return 0;
    case WM_TIMER:
        g_simulation.advance(1.0 / 60.0);
        InvalidateRect(window, nullptr, FALSE);
        return 0;
    case WM_PAINT: {
        PAINTSTRUCT paint{};
        HDC dc = BeginPaint(window, &paint);
        RECT area{};
        GetClientRect(window, &area);
        FillRect(dc, &area, reinterpret_cast<HBRUSH>(COLOR_WINDOW + 1));
        SetBkMode(dc, TRANSPARENT);
        SetTextColor(dc, RGB(35, 45, 60));
        const std::wstring heading = L"PIZ  |  Integrated Physics Workbench";
        TextOutW(dc, 24, 22, heading.c_str(), static_cast<int>(heading.size()));
        const auto& particles = g_simulation.particles();
        if (!particles.empty()) {
            const int x = area.right / 2 + static_cast<int>(particles.front().position.x * 20.0);
            const int y = area.bottom / 2 - static_cast<int>(particles.front().position.y * 20.0);
            HBRUSH brush = CreateSolidBrush(RGB(30, 125, 210));
            HBRUSH old = static_cast<HBRUSH>(SelectObject(dc, brush));
            Ellipse(dc, x - 8, y - 8, x + 8, y + 8);
            SelectObject(dc, old);
            DeleteObject(brush);
        }
        const std::wstring status = L"Foundation build  |  Fixed-step particle + gravity simulation";
        TextOutW(dc, 24, 52, status.c_str(), static_cast<int>(status.size()));
        EndPaint(window, &paint);
        return 0;
    }
    case WM_DESTROY:
        KillTimer(window, 1);
        PostQuitMessage(0);
        return 0;
    default:
        return DefWindowProcW(window, message, wparam, lparam);
    }
}
}

int WINAPI wWinMain(HINSTANCE instance, HINSTANCE, PWSTR, int show_command) {
    WNDCLASSEXW window_class{};
    window_class.cbSize = sizeof(window_class);
    window_class.lpfnWndProc = window_proc;
    window_class.hInstance = instance;
    window_class.hCursor = LoadCursorW(nullptr, IDC_ARROW);
    window_class.hbrBackground = reinterpret_cast<HBRUSH>(COLOR_WINDOW + 1);
    window_class.lpszClassName = kWindowClass;
    if (!RegisterClassExW(&window_class)) return 1;

    HWND window = CreateWindowExW(0, kWindowClass, L"PIZ Physics Workbench",
        WS_OVERLAPPEDWINDOW, CW_USEDEFAULT, CW_USEDEFAULT, 1100, 720,
        nullptr, nullptr, instance, nullptr);
    if (!window) return 1;
    ShowWindow(window, show_command);
    UpdateWindow(window);

    MSG message{};
    while (GetMessageW(&message, nullptr, 0, 0) > 0) {
        TranslateMessage(&message);
        DispatchMessageW(&message);
    }
    return static_cast<int>(message.wParam);
}
