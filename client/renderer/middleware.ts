import { NextResponse } from "next/server";
import type { NextRequest } from "next/server";

/**
 * Next.js Middleware for authentication gating and Cross-Origin headers.
 *
 * Authentication (when NEXT_PUBLIC_REQUIRE_AUTH=true):
 * - Checks for auth-session cookie on all requests
 * - Unauthenticated users are redirected to /auth/login
 * - /auth/login triggers MSAL Azure AD authentication
 * - After login, auth-provider sets the cookie
 *
 * This ensures NO application code loads for unauthenticated users,
 * reducing attack surface and preventing information disclosure.
 *
 * Cross-Origin headers (for Moorhen):
 * - Adds CORP headers for static files
 * - Adds COEP/COOP headers for Moorhen pages (SharedArrayBuffer support)
 */

// Paths that don't require authentication
const AUTH_EXEMPT_PATHS = [
  "/api/health", // Next-side liveness check for Azure Container Apps probes
  "/api/proxy/ccp4i2/health", // Django backend READINESS probe (LaunchGate /
                              // useServerReady). Polled before login and before
                              // the backend is up, so it must reach the proxy
                              // without an auth-session cookie. The Django
                              // health_check view is itself unauthenticated.
                              // (Same rationale as /reinspect/healthz below.)
  "/api/auth/", // Auth session API (cookie management)
  "/api/proxy/uniprot/", // UniProt REST API proxy (public data)
  "/auth/login", // Login page that triggers MSAL
  "/auth/callback", // MSAL redirect callback (completes auth flow)
  "/auth/teams-start", // Teams auth start (redirects to Azure AD)
  "/auth/teams-callback", // Teams auth callback (receives token)
  "/_next", // Next.js internals (static assets, webpack HMR)
  "/favicon.ico",
  "/reinspect/healthz", // Reinspect's readiness probe (DB-checked, auth-exempt on
                        // Reinspect's side too -- see pandda-inspect-api
                        // CLOUD_DEPLOYMENT.md §"Health probe"). Liveness/readiness
                        // probes need to reach it without an auth-session cookie.
];

// Paths that accept Bearer token authentication (for CLI tools like i2remote).
// These paths handle their own auth validation in the route handler downstream.
//
// IMPORTANT: list each prefix WITHOUT a trailing slash. Next.js's default
// `trailingSlash: false` canonicalizer strips trailing slashes from incoming
// URLs before middleware sees them -- so a request to `/api/proxy/pandda/runs/`
// arrives here as `/api/proxy/pandda/runs`, and a rule of
// `/api/proxy/pandda/runs/` would never match via `startsWith()`. The bug
// manifests as CLI POSTs (no auth cookie) silently redirecting to /auth/login.
// Listing the no-slash prefix matches both `/runs` and `/runs/2` (or any
// deeper sub-path), which is what we want.
const BEARER_AUTH_PATHS = [
  "/ccp4i2/render", // The scene render page, driven by a headless renderer that
                    // injects a bearer for a service identity (no login flow).
  "/api/proxy/ccp4i2", // CCP4i2 API proxy - validates Bearer token in route handler
  "/api/proxy/compounds", // Compounds API proxy - validates Bearer token in route handler
  "/api/proxy/pandda/runs", // PanDDA run-lifecycle proxy (POST trigger, GET poll, cancel).
                            // The route handler forwards the user's Authorization header
                            // to Reinspect; Reinspect's ccp4i2-api middleware validates
                            // the AAD JWT and stamps Run.triggered_by_oid.
  "/reinspect", // Reinspect SPA + asset + API proxy. Browser navigation reaches it
                // with an auth-session cookie (cookie-or-Bearer suffices for the
                // middleware); programmatic /api/v1/* calls from the SPA include
                // a Bearer token via MSAL. Reinspect's middleware then validates
                // the AAD JWT downstream (auth at the edge here is just gating
                // unknown traffic; the real check is on Reinspect's side).
];

// Check if path is exempt from authentication
function isAuthExempt(pathname: string): boolean {
  return AUTH_EXEMPT_PATHS.some((path) => pathname.startsWith(path));
}

// Check if this is a static file request
function isStaticFile(pathname: string): boolean {
  return (
    pathname.endsWith(".js") ||
    pathname.endsWith(".wasm") ||
    pathname.endsWith(".css") ||
    pathname.endsWith(".json") ||
    pathname.endsWith(".png") ||
    pathname.endsWith(".svg") ||
    pathname.endsWith(".woff") ||
    pathname.endsWith(".woff2") ||
    pathname.endsWith(".data") ||
    pathname.endsWith(".gz") ||
    pathname.endsWith(".html")
  );
}

export function middleware(request: NextRequest) {
  const { pathname } = request.nextUrl;

  // Check if authentication is required (set by environment variable)
  const requireAuth = process.env.NEXT_PUBLIC_REQUIRE_AUTH === "true";

  // Authentication check (if enabled)
  if (requireAuth && !isAuthExempt(pathname) && !isStaticFile(pathname)) {
    const authSession = request.cookies.get("auth-session");

    // Allow Bearer token auth for API proxy paths (CLI tools like i2remote)
    const hasBearerToken = request.headers.get("Authorization")?.startsWith("Bearer ");
    const isBearerAuthPath = BEARER_AUTH_PATHS.some((path) => pathname.startsWith(path));

    if (!authSession && !(hasBearerToken && isBearerAuthPath)) {
      // Redirect to login page with return URL
      const loginUrl = new URL("/auth/login", request.url);
      loginUrl.searchParams.set("returnUrl", pathname + request.nextUrl.search);
      return NextResponse.redirect(loginUrl);
    }
  }

  // Cross-Origin headers for static files (needed for Moorhen)
  if (isStaticFile(pathname)) {
    const response = NextResponse.next();
    response.headers.set("Cross-Origin-Resource-Policy", "cross-origin");
    return response;
  }

  // Full cross-origin isolation for Moorhen pages (SharedArrayBuffer support)
  if (pathname.startsWith("/ccp4i2/moorhen-page") || pathname.startsWith("/ccp4i2/render")) {
    const response = NextResponse.next();
    response.headers.set("Cross-Origin-Opener-Policy", "same-origin");
    response.headers.set("Cross-Origin-Embedder-Policy", "require-corp");
    response.headers.set("Cross-Origin-Resource-Policy", "same-origin");
    return response;
  }

  return NextResponse.next();
}

// Configure which paths the middleware runs on
export const config = {
  matcher: [
    // Match all paths except static assets, internal Next.js routes, and auth pages.
    // Internal routes (_not-found, _error) and auth pages are prerendered at build
    // time with no request context, so middleware must not run on them.
    "/((?!_next/static|_next/image|_not-found|_error|auth/|favicon\\.ico).*)",
  ],
};
