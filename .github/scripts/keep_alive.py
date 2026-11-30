"""Headless browser keep-alive script for Streamlit Community Cloud.

Visits the deployed Streamlit app using Playwright Chromium so that JavaScript
executes and the Streamlit WebSocket session connects. If the app is currently
hibernating, it automatically clicks the "Yes, get this app back up!" button
and waits for the app to finish booting.
"""

import os
import re
import sys
from playwright.sync_api import sync_playwright, TimeoutError as PlaywrightTimeoutError

WAKE_BUTTON_PATTERN = re.compile(r"yes,\s*get this app back up", re.IGNORECASE)
APP_READY_SELECTOR = '[data-testid="stAppViewContainer"]'


def find_and_click_wake_button(page) -> bool:
    """Search the main page and all iframes for Streamlit's wake-up button."""
    contexts = [page] + list(page.frames)
    for ctx in contexts:
        try:
            button = ctx.get_by_role("button", name=WAKE_BUTTON_PATTERN)
            if button.count() > 0 and button.first.is_visible():
                print("App appears to be sleeping. Clicking wake-up button...")
                button.first.click()
                return True
        except Exception:
            continue
    return False


def wait_for_app_ready(page, timeout_ms: int = 45000) -> bool:
    """Wait until the Streamlit app container is visible in main page or any iframe."""
    contexts = [page] + list(page.frames)
    for ctx in contexts:
        try:
            ctx.wait_for_selector(APP_READY_SELECTOR, state="visible", timeout=timeout_ms)
            return True
        except PlaywrightTimeoutError:
            continue
        except Exception:
            continue
    return False


def main() -> int:
    url = os.environ.get("STREAMLIT_APP_URL", "").strip()
    if not url:
        print("ERROR: STREAMLIT_APP_URL environment variable is empty.", file=sys.stderr)
        return 1

    print(f"Visiting {url} ...")
    with sync_playwright() as p:
        browser = p.chromium.launch(headless=True)
        context = browser.new_context(viewport={"width": 1280, "height": 800})
        page = context.new_page()

        try:
            page.goto(url, wait_until="domcontentloaded", timeout=60000)
            # Allow redirects, iframes, and initial JS to settle
            page.wait_for_timeout(10000)

            clicked = find_and_click_wake_button(page)
            if clicked:
                print("Wake-up button clicked. Waiting for app to boot...")
                page.wait_for_timeout(15000)
                ready = wait_for_app_ready(page, timeout_ms=60000)
                if ready:
                    print("App woke up and rendered successfully.")
                else:
                    print("Wake-up triggered, but app container did not confirm within timeout.")
            else:
                ready = wait_for_app_ready(page, timeout_ms=20000)
                if ready:
                    print("App is already awake and rendered successfully.")
                else:
                    print(f"Page loaded (title: {page.title()!r}); keeping session open briefly.")

            # Keep WebSocket session alive briefly to ensure activity is registered
            page.wait_for_timeout(10000)
            print("Keep-alive check completed.")
            return 0
        except Exception as exc:
            print(f"ERROR during keep-alive check: {exc}", file=sys.stderr)
            return 1
        finally:
            browser.close()


if __name__ == "__main__":
    sys.exit(main())
